# Second comparison with the wall and soil together

Keep the [original wall protocol](protocol.md), including all geometry,
material and drive coordinates. Add a flat half space at $z=0$ m using
the [elevated wire reference](../reference/method.md). The soil is
nonmagnetic with relative dielectric constant 13 and conductivity
0.005 S/m. Use its convention
$\epsilon_{r,\rm soil}=13-j\,59.96(299.8/7.1)\,0.005$.
There is no support, buried material or intersection with the plane.

At the same 1 V peak drive compare the fully loaded solution against
the **same wire over the same soil without the wall**. The columns
with prefix `air_` mean this soil-backed baseline. Carry over the four
primary limits, floors and last-step rules unchanged. Include both
complex field components above the plane with their reflected fields,
the change in port impedance, its derivative for motion of the wall
away from the wire along $+y$, and the internal loss of the wall.
Keep the free-space prediction as a separate control.

For both bare and loaded systems give absolute sky power and the
propagating and evanescent parts of power transmitted into the soil.
With the wall present, also count the absorbed power inside the wall.
Normalize the signed excess of this sum over the feed work by the
feed work. Require its absolute value below 0.1% for both systems.
The split powers are diagnostics. They have no separate percentage
acceptance gate.

Reflect **all** current interactions, including the wall acting on
itself through the ground. Use the independent spatial Sommerfeld
dyad and Chebyshev interpolation of the reflected field in the
volume, while preserving the original weak volume self field and
wire integration. Keep the original wire, material grid and sampling
controls. Vary the additional reflected-field interpolation and
ground power integration separately. Seal this prediction separately
from the free-space files before comparison.
