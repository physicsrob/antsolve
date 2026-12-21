# What would an analyzer see?

Sliding the panel into place beside the [insulated copper doublet](../../../docs/insulated-doublet.md)
moves the impedance by **0.373 Ω**. Bare copper gives **0.546 Ω**.
Yet an analyzer at a 50 Ω reference plane would see a **larger**
movement on the Smith chart with insulation. Both statements follow
from the same four impedances.

Use the differential antenna terminals as the reference plane.
Assume an ideal measurement of complex voltage and current, with the
launcher removed by calibration. The measured reflection at the coax
connector can differ.

| Change due to adding the panel | Bare | Insulated |
| --- | ---: | ---: |
| Magnitude of the change in impedance | 0.5463 Ω | 0.3735 Ω |
| Magnitude of the change in admittance | 0.5595 µS | 0.6702 µS |
| Distance between the two reflection points | 0.00005347 | 0.00006335 |
| Change in distance from the chart centre | −0.00000531 | −0.00000721 |

## One displacement, different coordinates

Let $Z_0$ and $Z_1$ be the impedances without and with the wall.
For admittance $Y=1/Z$ the exact relation is

$$
\Delta Z=-Z_1 Z_0\,\Delta Y.
$$

At a fixed voltage the current change per volt is **19.8% larger**
with insulation. But the magnitude of the impedance with the panel
falls from 988 to 746 Ω. It falls by almost the same factor without
the panel. The ratio of the two impedance products is 0.571. Multiplying
$1.198\times0.571$ gives 0.684, the ratio of the shifts in ohms.

With a real reference resistance of 50 Ω we can compute the complex
reflection difference directly, using impedances in ohms.

$$
\Gamma=\frac{Z-50}{Z+50},\qquad
\Delta\Gamma=\frac{100\,\Delta Z}{(Z_1+50)(Z_0+50)}.
$$

In this example $|\Delta\Gamma|$ grows by **18.5%**.
The movement is mostly around the chart. Subtracting just the
magnitudes gives a much smaller number and loses the direction.
Save both components at each position. Convert each reading to
impedance before taking the [four measurement differences](README.md).

## What does the wall absorb?

The response is linear in the drive amplitude, and power varies with
its square. Here are three different ways to compare panel heating.

| Quantity held fixed at the terminals | Bare | Insulated | Change |
| --- | ---: | ---: | ---: |
| 1 V peak | 9.597 nW | 11.515 nW | +20.0% |
| 1 mA peak | 9.366 nW | 6.414 nW | −31.5% |
| 1 mW accepted | 43.769 nW | 43.128 nW | −1.47% |

To hold current fixed, scale each 1 V solution to the voltage
required for 1 mA through its own $Z_1$. To hold accepted power
fixed, scale the panel heat by 1 mW divided by the original accepted
power. The first two rows use peak phasors. All heat values are
time averages.

**Only about 29% of the extra power delivered at 1 V ends up
in the wall.** On the insulated doublet the feed supplies 39.23 nW
more with the panel present. The panel takes 11.52 nW. Radiation
into the sky increases by 15.08 nW and power entering soil by 11.19 nW.
The copper and plastic account for another 1.44 nW together.
The [volume calculation](../volume/copper.md) gives 39.05 nW extra
at the feed and 11.52 nW in the wall. Measuring the change in
conductance alone would overestimate the wall loss.

## Check the arithmetic

From the checkout run `python -S -m experiments.sleeve.bench.readings`.
The [calculation](readings.py) uses the full-size site at 7.1 MHz
and the unrounded [surface](../site/copper.csv) and
[volume](../volume/copper.csv) records. Each method gives the same
direction for all three heating comparisons on both its meshes.

These are predictions at a specified reference plane, with the same
distributed drive on each wire stock. Calibrating a real launcher,
bounding the effect of the coax, and realizing the intended materials
on a scaled model remain parts of the [proposed experiment](README.md).
