# A wire can look longer even when the grid fits it exactly

**Refining four cells around the tip of a coax-fed pin moved the
reflection minimum up by 45.2 MHz.** Refining four cells in the middle
moved it by 0.82 MHz. The metal stayed the same length. A second
calculation with a static charge and no waves explains the direction
and scale of the effect.

This is a follow-up to the [unsuccessful vacuum monopole comparison](../coax/method.md#external-fdtd-comparison).
The [Ansys example](https://optics.synopsys.com/hc/en-us/articles/360042050134-Coaxial-fed-quarter-wavelength-monopole-antenna)
reports a reflection minimum at 2,133 MHz. A finite element calculation
put it at 2,187.47 MHz and a separate integral equation agreed closely
at two frequencies. Our first comparison missed the specified 2%
target by 0.55 percentage points.

![On a 31.25 mm pin, dividing two cells by the feed moves the minimum down 5.47 MHz. Dividing four around its end moves it up 45.20 MHz. Refining the entire grid moves it from 2,141.62 to 2,185.36 MHz.](tip.svg)

## What the saved grid tells us

The example uses a 1.17 mm radius metal pin, a 2.20 mm radius outer
wall and air. The pin sticks 31.25 mm out of a conducting plane.
The [saved project](https://optics.synopsys.com/hc/en-us/article_attachments/360056050894)
contains the grid coordinates and has [PEC snapping](https://optics.synopsys.com/hc/en-us/articles/360034382534-FDTD-solver-Simulation-Object)
enabled. Its smallest transverse spacings are 0.100 and 0.099875 mm.
Axial spacing is 3.125 mm throughout. The plane and tip both coincide
with grid coordinates. A cell along the pin is longer than the pin
is wide.

We used those axial spacings in a [separate cylindrical field calculation](yee.py).
The two circular boundaries lie exactly on radial grid lines. The first
run gave 2,141.62 MHz. Each doubling of the axial resolution moved the
minimum closer to the finite element result.

| Axial cells on pin | Spacing, mm | Minimum, MHz | Reflection, dB |
| ---: | ---: | ---: | ---: |
| 10 | 3.125 | 2,141.62 | −41.5 |
| 20 | 1.5625 | 2,168.45 | −38.1 |
| 40 | 0.78125 | 2,179.40 | −37.2 |
| 80 | 0.39063 | 2,183.71 | −36.9 |
| 160 | 0.19531 | 2,185.36 | −36.8 |

The [protocol](protocol.md) set 40 MHz as the size of shift that
would make this mechanism a leading explanation. The 10-to-80 change
is 42.09 MHz. Halving the radial spacing gives 42.26 MHz. Moving the
absorbing layer out gives 42.42 MHz. The depth of the minimum is more
sensitive to the radiation boundary. At ten cells the same change in
boundary moves the frequency by 0.96 MHz and the depth by 3.81 dB.

Changing the radii to their nearest grid coordinates along x gives
2,134.59 MHz and along y gives 2,134.65 MHz at ten cells. Both land
on the same sample as the published minimum when rounded to the
example's 301 frequencies from 1 to 3.5 GHz. The two circles are
sensitivity checks. A Cartesian grid has a different cross section,
and we did not run the commercial solver.

## Why the end matters

Near the tip the field turns from the side of the metal onto the
flat end. A coarse axial grid gives it too little freedom to change
over that short distance. Two explanations are easy to separate.

* **Propagation.** On a straight uniform grid the spatial phase of a
  vacuum wave advances by $2\arcsin(k\Delta z/2)$ per cell. The frequency
  change needed to keep the same phase over this pin is just −1.87 MHz.
* **End capacitance.** Hold a cylinder of twice the length at 1 V in
  a grounded enclosure. By symmetry we need only one half. The
  [electrostatic calculation](static.py) gives 0.54242 pF per half
  on the coarse grid and 0.53248 pF on the fine grid. Subdividing
  only the four intervals at the tip eliminates 98.0% of that excess.
  There is no feed or propagation in this calculation.

On the fine grid, changing the length by ±0.25 mm gives a capacitance
slope of 13.42 fF/mm. The 9.93 fF excess therefore looks like an
extra **0.740 mm** of pin. Doubling the enclosure size gives 0.739 mm,
and halving the radial spacing gives 0.742 mm. A simple inverse length
estimate translates that extension into a 50.6 MHz drop.

That estimate predicts the scale. A radiating pin has a different
charge distribution. Refining the feed and tip together moves the
minimum by 39.52 MHz, less than refining just the tip. The two local errors
partly cancel in the full calculation.

## What to conclude

The axial grid accounts for most of the 54 MHz difference in this
controlled test. It is a plausible explanation of the external miss.
We retain the original result. A decisive check in the published
model would refine the tip while holding the transverse grid, metal
dimensions, coax mode and port fixed.

**Every one of the 135 field solutions balances real power to within
$3\times10^{-15}$ of incident power.** The coarse grid conserves power
while storing too much electric energy near the open end. That is why
we also check individual regions, resolution and an independent physical
model. This is a bare monopole benchmark. It cannot resolve the
[historical insulated dipole measurement](../../../docs/coated-dipole.md).

See the [discrete equations and reproduction commands](method.md),
[complex reflection samples](fields.csv) and [charge and energy](static.csv).
