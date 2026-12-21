# A lossy jacket on metal, driven across a physical gap

At 285 MHz, adding two lengths of insulation to a 500 mm dipole
changes its input impedance by **3.41 + j21.57 Ω**. The jacket absorbs
**5.13 mW per accepted watt**. The geometry is available as a
[Python example](../../../examples/insulated_dipole.py).

## What did the two calculations share?

Both used the [same geometry and comparison rules](../jacket/protocol.md).
A 1 V peak ideal source drives two flat-ended PEC cylinders across a
2 mm air gap. The uniform current occupies a cylinder 0.5 mm in radius.
The 1 mm radius rods are covered from 3 to 245 mm on either side of
the centre by a dielectric of outer radius 1.5 mm and relative
permittivity $2.3-j0.05$. The material touches the rods. It stops 2 mm
short of the gap and 5 mm short of each tip. The rods are in free space.

The [installed method](../axial/method.md) solves for the magnetic field
on a two-dimensional cross section with an absorbing exterior. It
integrates dielectric loss through the volume, projects radiation from
air and differentiates the material equation with PyTorch. The
[separate integral calculation](../jacket/README.md) solves for surface
currents with outgoing Green functions. It also checks material loss by
integrating flux through the boundary. Neither method uses a fitted
effective wire radius. Both assume the same perfect rotational symmetry,
feed profile, phasors and material model.

## What agreed?

Compare [level 3](level3.csv) against the [refined integral result](../jacket/fine.json).
Errors are magnitudes of complex differences where applicable. The denominator is
the corresponding integral result, including the small difference itself
in the third row.

| Quantity at 1 V peak | Meridian calculation | Difference in parts per million |
| --- | ---: | ---: |
| Bare impedance | 72.47112 + j2.19156 Ω | 1.73 |
| Insulated impedance | 75.88330 + j23.76301 Ω | 1.52 |
| Change in impedance | 3.41219 + j21.57145 Ω | 0.22 |
| Dielectric heat | 30.7826 µW | 0.53 |
| Radiation | 5.96984 mW | 1.14 |
| Broadside $F_z$ along +x | −0.28555 − j0.71023 V | 1.49 |
| $dZ/d\mathrm{Re}\,\epsilon_r$ at fixed loss | 0.82505 + j7.47948 Ω | 1.03 |

The [first mesh](level1.csv) already agreed within 27 parts per million
on all seven. The largest change from [level 2](level2.csv) to level 3
was 5.1 parts per million. Even small modelling choices can matter much
more. In particular these differences cannot establish the accuracy of
a prediction for a particular connector or sample of plastic.

The [level 2 centred check](level2_difference.csv) perturbs only the real
part of the permittivity by 0.001. It agrees with the complex derivative
within 0.0064%. Reciprocity gives an additional bound. With peak current
$I$, the susceptibility derivative is proportional to the integral of
$E\cdot E$ divided by $I^2$. Bounding it by the integral of $|E|^2$
gives $|dZ/d\epsilon_r|\le 2P_{\rm heat}|Z|^2/0.05$ at 1 V. The replay
checks this bound and the response to replacing the jacket with vacuum.

The [first prediction](initial/level3.csv) used the sum of a vacuum
operator and a material correction. Direct weighting by inverse
permittivity avoids a subtraction for large dielectric constants.
We preserved both sets before opening the independent comparison.
The largest relative change in the seven observables was under 0.07
parts per million across all three levels.

## The continuous tube has different ends

For `VoltageSpan`, keep the full 500 mm tube open at both ends. A
[separate spectral expansion](../open_span.py) resolves the very narrow
2 mm voltage span with up to 1,024 current functions. The last two
[truncations](span.csv) differ by 4.9 mΩ. With this source the open
tube gives 72.371 + j1.168 Ω. A [control with metal end caps](../../physics/feed/README.md)
gives 72.469 + j1.518 Ω. Our first bare-tube test accidentally used that
capped value. Correcting the geometry leaves both benchmarks meaningful.
The public test compares against the open tube.

## Reproduce

From the checkout, with the installed dependencies and a single numerical
thread, run

```sh
python -m experiments.field.insulation 1 2 3 --controls
python -S -m experiments.field.check_insulation
```

The separate `python -m experiments.field.open_span` study uses SciPy
and NumPy. The [source study](../gap/README.md) varies the feed radius.
The [radiation tests](../flux/README.md) also show how using identical
meshes for two weakly different loads can greatly improve a subtraction.
