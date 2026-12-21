# A driven doublet above soil

Freeze the geometry, scales and comparisons before numerical predictions.
Keep the first outcomes, including any failures of refinement. Exchange
the reserved results only after both teams have committed their own
predictions and variations.

## The experiment

Use the [7.1 MHz equal-arm doublet and isolated support](../../assembly/wirecheck/protocol.md#doublet-and-isolated-support).
The two 10 m arms end 15 m above the reference plane. The 50 mm spaced
feeder legs connect to a 40 mm voltage span at 1 m. Apply a 1 V peak rise
in the positive y direction on uninterrupted perfect metal. Keep the
open support at x = 0, y = 0.086 m, from z = 2 to 14 m with radius 10 mm,
giving **50 mm of surface clearance**. All conductors are detached from
the plane at z = 0. Use metres and the positive-time phasor convention.

* **Controls.** Run both the bare doublet and the assembly with the
  support in free space. Retain the earlier full-space results.
* **Nominal soil.** Repeat both configurations above a homogeneous
  nonmagnetic half-space with relative permittivity 13 and conductivity
  0.005 S/m.
* **Reserved placement.** Move both conductors up by **1.25 m**, keeping
  the soil interface, voltage, horizontal coordinates and phase origin
  fixed. Repeat the bare and supported configurations at this height.
  No new gap search is part of the comparison.

Use $f=7.1\times10^6$ Hz, $k=6.283185308 f/(299.8\times10^6)$ rad/m,
$\eta=376.73$ Ω and
$\epsilon=13-j\,59.96(299.8\times10^6/f)\,0.005$. No dielectric body,
metal loss, physical feed break, earth connection or burial is included.

## Measurements

Record the input impedance $Z$. Compare the complex change on adding
the support, $\Delta Z=Z_{\rm with}-Z_{\rm bare}$, using identical
doublet resolution in the two solves. For the nominal height also
compare the change from free space to soil in each configuration.
The height slope moves all conductors along positive z. The gap slope
moves only the support along positive y. Both derivatives are of the
complex feed impedance in Ω/m, with fixed impressed voltage.

Use the [original oblique direction and polarizations](../../assembly/wirecheck/protocol.md#fixed-scales-and-decisions)
for the outgoing field including reflection. Store both complex components
of $F=\lim_{r\to\infty}r e^{jkr}E$ at 1 V. Also scale each solution
by the positive real factor $1/\sqrt{P_{\rm accepted}}$ to one accepted
watt. Test the vector changes on adding the support at each normalization.

Integrate coherent sky power, downward propagating transmission and
downward evanescent transmission separately at 1 V. The free-space
control uses the upper and lower hemispheres with zero evanescent
transmission. Compare their sum to accepted power
$\operatorname{Re}(1/Z)/2$. Also report the error if evanescent
transmission is dropped.

## Decisions

Measure the complex absolute error, or the Euclidean norm across the
two complex polarizations. Divide by the larger of the magnitude of
the independently calculated fine result and the fixed floor.

| Comparison | Limit | Floor |
| --- | ---: | ---: |
| Impedance and each specified change in impedance | 1% | 0.01 Ω |
| Common height and support gap slopes | 3% | 0.1 Ω/m |
| Complex field or support field change at 1 V | 2% | 0.1 µV |
| Complex field or support field change at 1 W | 2% | 10 µV |
| Accepted power and each power component at 1 V | 1% | 1 nW |

Require power imbalance below 0.1% of positive accepted work. Each
independent final refinement must move the corresponding result by less
than half the comparison limit. Treat an under-resolved result as
unresolved. Vary conductor resolution, reflected-current projection,
Sommerfeld integration and power integration separately. Check the
height and horizontal derivatives of the reflected reaction independently.

The free-space wire basis and self interactions come from the
[bend study](../../bends/methods.md). The support uses the
[earlier global cylinder basis](../../assembly/wirecheck/support.md).
Common assumptions include the thin open sheets, the finite electric
drive over intact metal, the wire geometry and the wire self treatment.
The verification must compute the reflected interaction, solve and
power integrals without importing the installed solver or reading its
predictions.
