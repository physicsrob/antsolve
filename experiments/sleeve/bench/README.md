# Does insulation change how much the wall detunes the doublet?

**Proposed test. No measurements.** At one frequency, keep the wire in
place as the panel moves. Measure differential input impedance, in complex
ohms. For bare (B) and jacketed (J) stock compare

* the jacket shift in air above the same soil, $K = J_0 - B_0$,
* the wall shifts $W_B = B_1 - B_0$ and $W_J = J_1 - J_0$, and
* $D = W_J - W_B$. Subscripts 0 and 1 mean wall absent and present.

Adding the bare wall shift to the jacketed antenna predicts D = 0.
A calculation that solves for changed currents can give D ≠ 0 even
with an additive correction to the equations. Freeze all four complex
predictions and their differences before inspecting the antenna data.

## Build a smaller pilot first

Keep the [example](../../../examples/feeder_wall.py) over soil, with
[these turns](../../../examples/feeder_clearance.py). The model has open
PEC tube ends, 1 V peak distributed over continuous metal and no mast.
Run the jacket from tip to tip over both arms, bends, legs and drive.
Use εᵣ = 2.3 − j0.01 for the jacket and 4 − j0.2 for the panel.

| Dimension in mm unless stated | Target | 1:5 pilot |
| --- | ---: | ---: |
| Frequency, MHz | 7.1 | 35.5 |
| Metal and jacket radii | 1, 1.5 | 0.2, 0.3 |
| Tip reach on each side, arm height | 10000, 15000 | 2000, 3000 |
| Leg spacing on centre, drive height | 50, 1000 | 10, 200 |
| Top and bottom bend radii, straight drive length | 10, 5, 40 | 2, 1, 8 |
| Panel centre (x, y, z) | 0, 301, 2500 | 0, 60.2, 500 |
| Panel size (x, y, z) | 1200, 150, 2400 | 240, 30, 480 |
| Soil εᵣ, conductivity in S/m | 13, 0.005 | 13, 0.025 |

Keep the panel front at y = 226 mm full size. The nearest wire axis is
at +25 mm, leaving 200 mm to metal and **199.5 mm to plastic**.
Scaling preserves conductivity divided by frequency. Measure complex
permittivities on coupons at the test frequency and survey soil at several
positions and depths before and after. Real copper, solid tips, dispersive
stock and layered soil need separate allowances. Save a prediction using
measured inputs alongside the ideal case. Never fit them to K or D.

Use matched copper lengths formed on the same jig, flush cuts and sparse
foam guides indexed to the **axes**. Photograph loaded and unloaded
positions against scales. Record sag, pitch, ovality and cracked bends.
Slide a uniform slab against stops on an independent nonmetallic frame.
Leave the frame in place. Check residual coupling by moving the parked slab
farther away and repeat the motion with an empty carrier.

## Keep the launch honest

Thread each uncut bridge once through a small wound toroid centred between
the bends. Keep winding and core within the straight span. Fix and choke
the outgoing coax. At low power calibrate the vector network analyzer to
the launcher connector. Characterize the transformation to series voltage
and current with identical single-pass loops and at least three known
loads spanning the expected impedances. Include loop parasitics.
Verify on a withheld complex load with both panel positions and each
wire diameter. Save raw complex sweeps, calibration and inverse transform.

Check linearity at a second power. Monitor shield current and repeat with
a different cable route and extra choke. Repeat with a shorter core and
simulate a narrower centred drive. The transformer can load the antenna
directly. [A fixed network](../../lab/cut/README.md) need not describe
this effect. A cut and balun would require a different feed model.

Save the complex readings. On the [full-size copper model](readings.md)
insulation reduces the panel's impedance shift by 32% yet increases
the distance between reflection points on a 50 Ω Smith chart by 18.5%.

## Decide what the data resolve

The [bare calculation](../../field/panel_ground/README.md) gives
$|W_B|$ = 0.563 Ω, just **0.0000534** in complex reflection at a direct
50 Ω plane using Γ = (Z − 50)/(Z + 50). A 0.1 mm pilot placement error
alone corresponds locally to about 0.0032 Ω in $|W_B|$. Check the inverse
calibration sensitivity before building the antenna.

The [full-size copper calculation](../site/README.md#the-wall-and-the-wire-together)
predicts $D=0.149-j0.098$ Ω. With the screen below the total allowance
for this contrast is just **59 mΩ**. The four mean impedances that
enter the difference each contribute uncertainty even if the repeats
agree exactly. A uniform 10 mΩ allowance per reading would use 40 mΩ
of that budget before construction or fixture errors. Recalculate
the budget at the pilot frequency using the actual stock and fixture.

Remount in order **B J J B B J J B**. Per mount take four equally timed
readings in wall order **0 1 1 0** to cancel linear drift. Save one CSV
per configuration at the stated frequency, in acquisition order.
Copy the [blank worksheet](template.csv) to `pilot.csv` and fill the
last three columns. Pair adjacent mounts 1–2 through 7–8.
Use de-embedded R + jX and an absolute complex reading error radius u from
calibration, drift and repeat sweeps. Retain timestamps and environmental
records separately. Run from the checkout with Python's standard library.

~~~sh
python -S -m experiments.sleeve.bench.reduce pilot.csv
~~~

For each contrast, the script averages the four pairs and reports the
largest distance from that mean plus the corresponding reading allowance,
maximizing the sum over pairs. Add separate bounds
for fixture controls, construction, soil, materials and [numerical
refinement](../../lab/reliability/README.md) of that contrast. This is an
engineering screen. Unknown bounds or a combined radius above one third
of the predicted magnitude leave that test unresolved. Otherwise flag a
miss if the complex residual exceeds the radius. D also excludes simple
superposition only if $|D_{measured}|$ exceeds the radius. Report every miss.
A failed or unresolved bare control blocks attribution. The pilot alone
cannot validate the full site or separate wall heat from conductor loss.
