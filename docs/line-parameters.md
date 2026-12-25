# Two insulated wires

How far apart must two wires sit to make a uniform 220 Ω differential
line at 10 MHz? With the materials below, **5 mm between centres**
comes close. Move the wires together until only 0.1 mm of air
separates their jackets.
The impedance falls to about **113 Ω**, and the heat per metre at
a fixed voltage rises more than eightfold.

## Specify both jackets

Use metres for the radii and the centre spacing. Each metal core
is a perfect conductor inside a concentric dielectric jacket.
Omit `outer_radius` for a bare wire. The imaginary part of passive
permittivity is nonpositive under Antsolve's positive-time convention.

```python
import torch
from antsolve import DefaultSolver
from antsolve.solvers.coated import RoundConductor

left = RoundConductor(0.5e-3, outer_radius=1.0e-3, epsilon_r=2.3 - 0.04j)
right = RoundConductor(0.8e-3, outer_radius=1.3e-3, epsilon_r=4.0 - 0.16j)
mm = torch.tensor(5.0, dtype=torch.float64, requires_grad=True)
line = DefaultSolver().line_parameters(left, right, spacing=mm * 1e-3, frequency_hz=10e6)
z = line.characteristic_impedance
(slope,) = torch.autograd.grad(z.real, mm)
print(z.item(), slope.item(), line.jacket_heat(2.0).tolist())
```

The snippet uses the default angular order of 64. From the root of
the source archive or checkout, run [`python examples/insulated_pair.py`](../examples/insulated_pair.py)
to compare orders 64, 96 and 128. It prints both spacings at order 128.
Heat is time-averaged, with 2 V **peak** between the wires.

| Centre spacing | Impedance | Change in real part per mm | Left heat | Right heat |
| ---: | ---: | ---: | ---: | ---: |
| 2.4 mm | 112.949 + j0.670 Ω | +82.13 Ω | 26.70 µW/m | 31.52 µW/m |
| 5.0 mm | 220.399 + j0.364 Ω | +25.70 Ω | 3.54 µW/m | 3.47 µW/m |

The gradient is local. At the tighter spacing a 10 µm increase
would raise the real part of the impedance by about 0.82 Ω.
Use a fresh solve for a large change of spacing.

## What the calculation includes

For a long straight pair, the dominant electric and magnetic fields
lie in a plane perpendicular to the wires. This is the **quasi-TEM**
approximation. The solver sets equal and opposite charges on the
conductors, matches the electric potential and normal displacement on
both circular jackets and solves for their polarization together.
At close spacing the field is strongest where the jackets face each
other. Treating each jacket in isolation [changes the impedance by
10.44%](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/transverse/README.md) at the closer spacing.
An independent solution on a mesh across the whole section checked
the capacitance, heating and their sensitivities.

The returned `LineSection` describes that uniform section at one
frequency. Each electrical measurement is a double-precision tensor.
Keep the angular order fixed while differentiating.

| Attribute or call | Meaning |
| --- | --- |
| `capacitance`, `inductance` | Complex F/m including dielectric loss, and external H/m |
| `characteristic_impedance` | Forward differential voltage divided by current in Ω |
| `propagation_constant` | Complex γ for a wave proportional to exp(−γz), in inverse metres |
| `attenuation`, `phase_velocity` | Real part of γ in Np/m and speed in m/s |
| `effective_permittivity` | Complex capacitance divided by its value in air |
| `jacket_heat(voltage)` | Two values in W/m for a peak differential voltage |
| `jacket_conductance`, `conductance` | Two shunt contributions and their sum in S/m |
| `capacitance_sensitivity` | Complex partials of capacitance with respect to the two relative permittivities |

Allow a positive air gap between the outside surfaces. With non-air
material, the product of free-space wavenumber, centre spacing and
the largest square root of the magnitude of relative permittivity
(including air) must be at most 0.3. This limits the electrical
size of the cross section. It does not set an error tolerance.

`order` controls the number of angular harmonics on each jacket. It
defaults to 64 and accepts integers from 8 to 512. A bare pair uses an
exact electrostatic formula and reports order 0. `relative_residual`
checks the linear system. `relative_change` compares capacitance and
internal field measures with a calculation at two thirds the order.
A large change stops the solve. Raise the order and compare the actual
quantities of interest on successive resolutions before using the result.

## What returns on the other wire?

Unequal insulation can make the two metal currents differ even for a
wave on a straight, infinite line. The difference can return through
the surrounding field as displacement current. In one [full Maxwell
calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/guided/README.md), the phase index
differed from the transverse prediction by only 0.11%, yet the sum
of the two wire currents was 4.8% of their difference. Phase accuracy
alone tells us little about common current.

Use the [insulated doublet](insulated-doublet.md) for a finite line
with a launch, bends, metal loss, radiation, common current or a nearby
wall. [Standing waves on two finite lengths](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/line/README.md)
give a useful cross-check. For the 50 mm pair at 7.1 MHz the two
methods agree within 0.008% on the change in characteristic impedance
when both wires are covered. A [straight symmetric dipole](insulation.md)
has a separate solution that resolves the fields at the jacket ends.
