# Two monopoles on a square sheet

## Experiment

[Mann’s Fig. 2.13](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=95)
shows a 6.35 mm diameter tube on a 1.22 m square aluminium sheet,
fed through a BNC bulkhead below the sheet. Mann calibrated at the
base with an open, short and matched load. He varied frequency to
locate zero reactance. We use two of his
[measured frequencies and resistances](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
at the reported heights. All values below are in equivalent dipole Ω,
twice the physical monopole impedance as in his Table 2.3.

## Models and comparison

The [existing calculation](../square/README.md) drives a band of the
open tube on a perfectly conducting square. We adjust the innermost
rings of the sheet to accommodate a coaxial feed, keeping the tube
and its drive. Then we replace the drive with an explicit air line,
read at the opening in the sheet. For this first control the pin and
tube have the same radius, 3.175 mm. Two further controls isolate the
tube end and screen outline. The [last row](../coaxial/york.csv)
solves the disk again with a rotationally symmetric aperture and
a flat underside. The 3D calculation includes both sides of a
63.5 mm coaxial shield below the screen.

| Model | 74 mm at 886.73 MHz | 295 mm at 238.89 MHz |
|---|---:|---:|
| Measured | 64.30 + j0 | 78.11 + j0 |
| Original square, open tube, band | 63.83 − j16.12 | 79.92 − j3.79 |
| [Same band on the new mesh](york.csv) | 63.83 − j16.12 | 79.92 − j3.79 |
| Open tube, flush coax | 63.41 − j16.41 | 79.82 − j3.95 |
| Closed tip, flush coax | 64.32 − j14.60 | 80.12 − j3.22 |
| Closed tip and coax on an equal-area disk | 68.98 − j11.53 | 94.47 + j7.98 |
| Independent axial disk model | 68.85 − j11.52 | 94.49 + j7.23 |

Changing the mesh around the aperture alone moves the complex
impedance by less than 0.001 Ω at either height. Substituting a flush
line moves the open tube result by 0.52 and 0.18 Ω, respectively. Its
reactance is slightly more negative in both cases. Closing the tip
moves reactance back by 1.81 and 0.74 Ω. Mann discusses current returning
inside the [open brass tubes in §2.5.3](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=101).

Changing the outline alone in the two capped models moves complex
impedance by **5.58 and 18.20 Ω**. At 295 mm this raises the predicted
resistance by 14.35 Ω. On the disks the differences between the 3D
and axial solutions are 0.13 and 0.74 Ω. The two calculations differ
in the treatment of the shield and screen underside as well as in
numerical method. There are no disk measurements for this test.

For the open tube with the flush line a [lossless 50 Ω delay](method.md#the-two-york-stations)
of any length could give zero reactance only at 60.75 or 164.62 Ω for
the 74 mm tube and 79.48 or 125.81 Ω for the 295 mm tube. Those differ
from the measured values. This comparison holds the calculated
geometry and the reported data fixed.

## Exposed center pin

At 886.73 MHz we narrowed the pin and shield to one quarter of their
former radii. The center pin of radius 0.794 mm now projects above
the sheet to a flat shoulder on the 3.175 mm radius tube. We set the
shoulder one tube radius high, then one diameter high. The tip stays
at **74 mm**. These two [specified controls](protocol.md#follow-up-at-74-mm)
use the same 1.22 m square, open tip and readout at the sheet.

| Transition | Calculated impedance | Change from flush | Local estimate of added X |
|---|---:|---:|---:|
| Flush, full pin radius | 63.41 − j16.41 | — | — |
| [3.175 mm exposed pin](pins.csv) | 63.08 − j7.83 | −0.33 + j8.58 | +9.81 |
| [6.350 mm exposed pin](pins.csv) | 64.47 + j2.92 | +1.06 + j19.33 | +19.62 |

A narrower pin leaves more space around the current path for magnetic
field. Its [estimated extra inductance](protocol.md#expected-effect-of-exposing-a-narrow-pin)
predicts the positive reactance shift and its scale. The full-wave
calculations also include the altered electric field around the shoulder.

For the 6.35 mm shoulder, [doubling the local resolution](refined.csv)
along the pin, tube base, cable, short, shoulder and inner sheet changes
64.469 + j2.921 to 64.467 + j2.915 Ω. The magnitude of the change is
**0.0063 Ω**. The number of independent currents rises from 2,030
to 2,655. Both meshes have 16 facets around each conductor. This
check leaves the outer screen grid and circular approximation fixed.

The two reactances fall on opposite sides of the measured zero. Both
resistances stay within 1.3 Ω of 64.30 Ω. For comparison, the
[length-only calculation](../resonance/cuts.csv) with the original
voltage band needs **76.84 mm** to reach zero reactance at this
frequency. It then gives **72.01 Ω**. Measuring both components helps
distinguish a change in the transition from a change in tube length.
Mann reports a 1 mm cut tolerance. We have no verified dimensions
for the shoulder, protruding pin, plastic support or solder, so these
results cannot identify the actual transition.

The [method and reproduction commands](method.md#reproduce) cover
these calculations and the [corresponding box study](README.md).
