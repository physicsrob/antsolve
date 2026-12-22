# Upper resonance of a flat-ended cylinder on a coaxial pin

The [screen study](README.md#a-projecting-pin-and-a-flat-metal-base)
evaluated the reactance at the top height read from Brown and
Woodward's Fig. 5. A few centimetres can represent hundreds of ohms
near a narrow peak. This follow-up asks where the predicted reactance
actually passes through zero. The earlier results and the measurements
are known.

## Geometry and comparison fixed before the new height scans

Use the [same ten diameters and solid trace](../expanded/metal.md#vary-the-diameter)
and the [same coaxial pin](predict.py) as in the previous comparison.
First use the circular screen of radius 1.8288 m, then hold the entire
feed fixed and use an infinite conducting plane. The authors laid a
wire mesh on the earth, as described on [p. 257](https://www.worldradiohistory.com/Archive-IRE/40s/IRE-1945-04.pdf#page=83).
Use perfect metal, air inside the line and air below the disk. The
aperture model omits the soil, screen weave and exterior of the feed
line. The reference plane stays at the surface.

* Apply the [original search](../expanded/pipes.py) on each surface.
  At 60 MHz scan the electrical top height from 66° through 198° every
  6°. Bisect each interval where X falls from nonnegative to negative
  12 times. Evaluate once at the midpoint of the final bracket. Keep
  missing and multiple brackets visible. Never choose a root by
  looking at its distance from the measurement.
* Use level 1 throughout. At each level 1 crossing, evaluate level 2
  at heights 0.1° to either side to check that a downward crossing
  remains inside that interval. If this fails, inspect that station.
  Every solve must have positive resistance, relative residual below
  0.0001 and relative power discrepancy below 0.001 at order 48.
* Compare mean absolute height differences on the first eight
  diameters, where both original wire solvers bracketed a zero.
  Also show all ten for every model with an unambiguous crossing.
  Report the change due to a finite screen separately from the change
  due to replacing the uniform gap current with the pin and line.
  This additional check leaves the original overview selection intact.
