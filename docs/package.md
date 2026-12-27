# Antsolve

Antsolve computes antenna impedance, currents, fields and radiation patterns in Python. Calculations run in double precision on the CPU.

Antsolve requires Python 3.10 or newer. On macOS, the required PyTorch wheels are available for Apple silicon only. Linux users can [skip the NVIDIA libraries](#linux-cpu-only-installation) for a smaller download.

In a virtual environment, run

```sh
python -m pip install antsolve
```

If you already have a NEC-2 file, you can run it from the command line.

```sh
antsolve myantenna.nec
```

Pip installs NumPy, PyTorch and Numba with Antsolve. Numba compiles the surface routines and the wire kernels for large Sommerfeld jobs on first use. Both examples below run with the installed package alone.

## Linux CPU-only installation

On Linux, install the CPU build of PyTorch first to avoid downloading CUDA.

```sh
python -m pip install torch --index-url https://download.pytorch.org/whl/cpu
python -m pip install antsolve
```

If you already have a compatible version of PyTorch, you can skip the first command.

## Run a NEC-2 file

This 49 cm vertical (`GW`) stands on perfect ground (`GN`). The program drives its base (`EX`) and requests a pattern (`RP`) at three frequencies (`FR`).

```python
from antsolve import simulate

deck = """CE Quarter-wave vertical over perfect ground
GW 1 15 0 0 0 0 0 0.49 0.003
GE 1
GN 1
FR 0 3 0 0 144 2
EX 0 1 1 0 1
RP 0 91 1 1000 0 0 1 0
EN
"""
run = simulate(deck)
for result in run.results:
    z = result.impedances[0]
    print(f"{result.frequency_mhz:.0f} MHz   {z.real:.1f} {z.imag:+.1f}j ohm")
```

At 146 MHz the predicted input impedance is **37.4 + j5.2 Ω**. Use `run.listing` for the report and `run.artifacts` for the requested files. The Python call writes nothing to disk. To run an existing file, pass its contents to `simulate` as text or bytes.

To try the command line, save the lines from `CE` through `EN` as `antenna.nec`. Use a new name for each report. The runner refuses to overwrite existing files.

```sh
antsolve antenna.nec -o antenna.out
antsolve --compat antenna.nec -o historical.out
```

The default solver integrates the field equation along each wire and refines ends, bends and branches locally. To reproduce a historical NEC-2 calculation at the original segment centers, use `--compat` or `antsolve.compat.simulate` with the original cuts. Neither method requires an external NEC executable.

Free-field input follows NEC2DX. For January 1981 fixed columns, pass the original bytes with `dialect="fixed-bz"` or use `--dialect fixed-bz`. Unsupported combinations can raise `antsolve.Unsupported`. Report banners, timings and final digits can differ from the historical programs.

## Design a wire antenna in Python

What happens to low-angle gain if you raise a horizontal dipole on the 20-meter band? Define the height as a parameter and hold the wire lengths, feed and mesh fixed. Distances are in meters and frequency is in Hz.

```python
import torch
from antsolve import DefaultSolver
from antsolve.design import Point, Soil, Voltage, mesh_for, wire

def dipole(height):
    a, b = Point(-0.025, 0, height), Point(0.025, 0, height)
    wires = {
        "left": wire(Point(-5, 0, height), a, radius=0.001),
        "right": wire(b, Point(5, 0, height), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)

solver = DefaultSolver()
soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
mesh = mesh_for(*dipole(6), max_length_m=0.25)

def gain_dbi(height, elevation):
    antenna = solver.solve(*dipole(height), mesh=mesh, ground=soil, frequency_hz=14.2e6)
    gain = antenna.gain(azimuth_deg=90, elevation_deg=elevation)
    return 10 * gain.log10()

for height in (6, 12):
    print(f"{height} m   {gain_dbi(height, 15):.1f} dBi")

h = torch.tensor(12.0, dtype=torch.float64, requires_grad=True)
slope, = torch.autograd.grad(gain_dbi(h, 15), h)
print(f"{slope.item():+.2f} dB per meter")
```

At 15° elevation the gain increases from **0.2 dBi** to **6.3 dBi**. At 12 m its local rate of change is **+0.58 dB per meter**. Gain is relative to accepted power. Azimuth runs from +x toward +y and elevation is measured from the horizon. Here 90° azimuth looks broadside to the wire.

The wire design interface supports round wires, one voltage source, series components, free space, perfect ground and homogeneous soil. Reuse a `Point` wherever conductors join. Keep connections and cuts fixed for derivatives. For a NEC-2 comparison, use `from antsolve import NEC2` and set `solver = NEC2()`.

With `Soil` the default is `ground_model="reflection"`, the `GN 0` approximation. For low wires try `ground_model="sommerfeld"` at fixed frequencies. Both support geometry derivatives. Use reflection for frequency derivatives.

The first eligible large Sommerfeld job with fixed soil in each process takes
extra time at the start while Numba compiles the wire kernels. Later eligible
jobs in that process skip this step. These kernels have
no persistent cache. Small wire jobs still use PyTorch.

## Check a prediction

* Try `mesh = mesh.subdivide(wire_factor=2, drive_factor=2)` and repeat the gain calculation. Check slopes against small changes in geometry.
* Use `from antsolve import diagnostics`. To integrate the vertical’s pattern over the whole sky, replace its `RP` line with `RP 0 19 37 1002 0 0 5 10`. Rerun the deck and inspect `diagnostics.pattern_power(result).residual_w` for each result.
* For a Python design, `diagnostics.power_balance(antenna)` compares two angular grids. In `gain_dbi` above, call it just after `solver.solve`. For wires over soil, inspect `nonpositive_input` and `excess_w`. Radiation into the sky can reveal excess power. A deficit alone cannot tell you how much entered the ground.
* The default solver warns about unresolved crossings, close parallel wires, failed surface closure checks and unused trailing `FR` cards. It rejects overlapping wire spans and checks some passive wire models over soil for excess radiation. Catch `antsolve.AccuracyWarning` in Python. Check geometry and power even when the mesh appears stable.

## Other models and larger calculations

`DefaultSolver().solve_dipole` resolves insulation and a physical gap on a straight symmetric dipole in free space. `solve_monopole` models a coax-fed rod on a circular disk or infinite plane. `line_parameters` gives differential impedance, propagation and jacket heating for a uniform pair of round wires.

For bent or jacketed conductors, multiple drives, metal joints and nearby dielectrics, use `DefaultSolver().prepare_surfaces`.

The source examples include a ladder line beside a pipe, a beam on a mast and a whip on a metal roof. For a routed coax shield, `antsolve.solvers.joint.coax_roof` builds the exterior metal and `coax.solve` connects its ports to the interior transmission line.

For large decks, `--max-actions` limits scheduled work and `--max-matrix-mib` limits each main dense matrix. Joining saved conductors can require a larger matrix on restart. Allow extra memory for other arrays and results. Keep the solver, dialect and subdivisions fixed for restarts.

The [documentation](https://github.com/physicsrob/antsolve/blob/v0.5.2/docs/README.md) covers solver and restart choices, numerical checks, surface models, the card reference and worked examples. See also the [comparison with measured antennas](https://github.com/physicsrob/antsolve/blob/v0.5.2/docs/antenna-validation.md) and the [standalone Yagi optimizer](https://raw.githubusercontent.com/physicsrob/antsolve/v0.5.2/examples/yagi_rejection.py).

Antsolve’s code is licensed under Apache-2.0. Both packages include `LICENSE` and `NOTICE`. If you publish results, please cite the version you used. The source archive includes `CITATION.cff`.
