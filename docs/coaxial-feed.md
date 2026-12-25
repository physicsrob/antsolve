# A coax-fed monopole on a conducting screen

Where does the analyzer see the antenna? A rod can be soldered to a
pin above a ground plane, with the coaxial connector opening in the
plane and the calibration plane further down the line. These are
three different positions.

`DefaultSolver().solve_monopole` requires **rotational symmetry**.
Center the straight rod and circular coaxial aperture on a thin
conducting disk or omit `screen_radius` for an infinite plane.
The calculation resolves fields at the opening, rod ends and disk rim.
It uses NumPy and PyTorch on the CPU.

For an off-center feed or current on the outside of a bent cable,
use the [finite roof and shield model](roof-coax.md). It represents
the feed with a voltage band and couples the exterior to a specified
transmission line.

## Specify a physical launch

This 125 mm rod has a radius of 0.5 mm. Its thicker pin ends flush
with a 100 mm radius disk. The coax dimensions give 50.046 Ω.

```python
from antsolve import DefaultSolver
from antsolve.solvers.axial import CoaxialFeed

feed = CoaxialFeed(pin_radius=0.000625, wall_radius=0.002095, epsilon_r=2.1)
rod = dict(height=0.125, radius=0.0005, frequency_hz=599.6e6, screen_radius=0.100)
solver = DefaultSolver()
result = solver.solve_monopole(**rod, feed=feed)
print(result.impedance.item())           # about 23.64 + 12.29j ohm
print(result.line_impedance)             # TEM reference impedance in ohms
print(result.reflection.item())          # voltage reflection on this coax
print(result.far_field([[0.8, 0, -0.6]]))  # below the disk
print((result.radiated_power() / result.accepted_power).item())
```

Hynes and Vaughan measured about **23.00 + j10.94 Ω** on this disk
under one interpretation of the analyzer correction. The opening
dimensions and dielectric are model assumptions. Extending the screen
to a radius of 450 mm changes the calculated impedance to about
**38.76 + j28.57 Ω**. See [all four disks and the measurement
conventions](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/coaxial/README.md).

* All distances are in metres. The ground is at `z=0`. The flat metal
  tip is at `z=height`. The exposed pin runs from zero to `pin_height`
  and the rod continues from there to the tip. Both are solid PEC.
  The rod may be thinner or thicker than the pin. A flush rod must
  leave part of the opening exposed. A raised rod can overhang the wall.
* `wall_radius` is the **inside** radius of the outer conductor.
  The homogeneous, lossless line fill ends at the opening.
  `epsilon_r` defaults to 1. The line is uniform below the screen.
* For insulation above the screen, import
  [`Jacket`](insulation.md) from `antsolve.solvers.axial` and pass it
  as `jacket=` to `solve_monopole`. Its start and end are
  measured from the screen and default to the rod base and tip. A
  clearance between the jacket and rod is air. For example,
  `Jacket(0.005, 2.1, start=0.0261)` leaves the first 26.1 mm bare.
  Use a negative imaginary permittivity for loss in the jacket.

## Specify the reference plane

By default, `voltage` is **one volt peak of total TEM voltage at the
opening**. Set a signed `reference_distance` on the feed to place
the source and readout together at another plane on the same ideal
line. Positive distances move toward the generator. Negative distances
apply additional de-embedding. Changing this distance leaves the
metal, dielectric and radiating origin fixed.

```python
from dataclasses import replace

cable = replace(feed, reference_distance=0.012)
remote = solver.solve_monopole(**rod, feed=cable)
print(remote.impedance.item())
print(abs(result.reflection.item()), abs(remote.reflection.item()))
```

The two magnitudes agree. With $e^{j\omega t}$, line wavenumber
$\beta=k\sqrt{\epsilon_c}$ and signed distance $d$,

$$
\Gamma(d)=\Gamma(0)e^{-2j\beta d},\qquad
Z(d)=Z_c\frac{1+\Gamma(d)}{1-\Gamma(d)},\qquad
Z_c=\frac{\eta\log(b/a)}{2\pi\sqrt{\epsilon_c}},
$$

where $a$ and $b$ are the pin and wall radii. A fixed total voltage at
a different plane can change the current, radiated field and supplied
power. To compare with a **50 Ω** analyzer at that plane, compute
`(remote.impedance - 50) / (remote.impedance + 50)`. A phase rotation
alone assumes that the two reference impedances agree.

## Check a result

The returned voltage, current, impedance and power are for the
**physical monopole**. When a source reports equivalent dipole
impedance, double this impedance once. This conversion is a reporting
convention for a finite disk. Only an infinite plane gives an exact
image of the exterior field above it.

* Compare `level=1` with 2 or 3. Inspect `relative_residual` and check
  `accepted_power` against `radiated_power() + absorbed_power()`.
  Large disks may need a higher angular order such as
  `radiated_power(order=48)`. All powers are in watts.
* `far_field` returns Cartesian $r e^{jkr} E$ in volts at fixed unit
  directions. A disk can radiate into both hemispheres. An infinite
  plane returns zero below the plane and the upper limit at grazing.
* Peak voltage and jacket permittivity support PyTorch derivatives.
  Keep geometry, line properties, frequency, mesh level and observation
  directions fixed. Re-solve for each new geometry or frequency.

The [aperture](../antsolve/solvers/axial/_coax.py) matches the constant
TEM mode and all higher radial modes of the discretized coax. Those
higher modes decay down the line and account for fringing at the mouth.
The solver rejects a propagating higher axisymmetric mode. For the [disk
calculation](../antsolve/solvers/axial/_monopole.py) the lower face is
solid PEC, with the feed shielded from the lower exterior. No exterior
cable current, solder geometry, disk thickness, off-axis hardware or
metal loss enters. A square plate has different edge distances.

The [measurement replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/coaxial/README.md)
separates these geometry assumptions from numerical convergence.
The [independent integral calculation and finite cable
checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/coax/method.md) give the line equations
and describe the test standards.
