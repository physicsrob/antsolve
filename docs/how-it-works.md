# How NEC-Neo finds the beam

On a 14-element Yagi, only one of the parallel rods connects to the
transmitter. Shorten one of the other thirteen and the reading on your
SWR meter can change. How does the transmitter know?

**The other thirteen rods are antennas too.** The driven rod induces
currents in them. They radiate back toward it, toward one another and
out into the world.

NEC-Neo is an antenna simulator. Give it a [NEC-2 file](cli.md) or
[describe the antenna in Python](design.md). It finds the currents
that make all those interactions consistent. In Python you can also
work backwards from a desired pattern to a set of dimensions.

## How two wires can point a beam

Imagine two identical short vertical wires a quarter wavelength apart
in free space. Suppose their currents have equal amplitudes, with B
peaking a quarter cycle after A.

![Far to the left the electric fields arrive half a cycle apart and cancel. Far to the right they arrive together and add.](figures/how-it-works.svg)

**To the right**, the wave from A travels an extra quarter wavelength.
That takes a quarter cycle, exactly the head start A had. The waves
arrive together and the electric field doubles.

**To the left**, B starts later *and* has farther to go. The delays
add up to half a cycle. Every crest meets a trough.

This is why the solver adds the fields before calculating power.
Adding the power of the wires would miss the beam entirely.

## Where the currents come from

On the Yagi we know the feed voltage. We need the current amplitude
and timing, or *phase*, along every rod. At one frequency, a single
complex number records both at a given point.

The key constraint comes from the metal. On a perfect conductor, away
from the feed, the electric fields along the surface must cancel.

NEC-Neo divides each wire into segments and represents current as a
sum of overlapping shapes spanning adjacent segments. Each column of
a matrix describes the field one shape produces along every wire,
including its own. Solving the equations together gives the amplitude
and phase of each shape. This is the **method of moments**.

Now shorten one passive rod. Its field changes the current drawn at
the same feed voltage. That changes the input impedance, voltage
divided by current, and can move the SWR meter. To get the pattern,
the solver reuses those currents for every direction.

## Which rod should I cut?

A deep null straight back can still leave a strong lobe off to one side.
For our [70 cm Yagi](yagi.md), we scored designs on the strongest lobe
anywhere in the rear half of the horizontal pattern, forward gain and
how well the antenna matched a 50 Ω line.

How would that score change if you lengthened the first director
slightly? PyTorch traces the score back through the fields, currents
and geometry. This is **backpropagation**. One backward pass gives
slopes for all 14 lengths and 12 positions, including how moving one
rod affects the currents in all the others.

The optimizer uses those slopes to change the dimensions, then solves
again. We optimized at three frequencies, rounded to millimetres and
checked 41 frequencies with different wire divisions. At [435 MHz](yagi.md#what-changed-across-the-band)
the predicted SWR got worse, from 1.07:1 to 1.38:1. Yet the strongest
rear lobe fell **9.4 dB** relative to the forward beam.

## How to catch an impossible answer

A lossless antenna in free space must radiate every watt it accepts.
On a [doublet with a two-wire feeder](solver-interface.md#change-one-choice),
historical NEC-2 predicted **1.62 watts out for every watt in**.

Use [compatibility mode](solver-interface.md) (`--compat`) to reproduce NEC-2’s
test of the wire equation at segment centres. **Modern**, the default
for files and Python, integrates the equation along the wire, weighting
it with the same shapes used for current. This is called Galerkin
testing. Modern also adds resolution near bends and open ends and
accounts for wire radius in nearby interactions.

Modern balanced the power on that doublet. We also checked the
[power flowing through an imaginary box around the bends](galerkin.md#what-changed-the-decision).
With no source or load inside, as much should enter as leave.
The imbalance fell from 64% to 0.38% of input power.

On [six measured Yagis](validation.md#how-close-is-the-prediction-to-a-real-antenna),
both solvers missed forward gain by about 0.3 dB on average. On the
three-element Yagi, both predicted about 15 dB front-to-back. The
measured ratio was 8 dB. Check the quantity you plan to rely on.

## When the wire model runs out

The wire calculation spreads current evenly around each cross section.
Bring conductors close enough and current can crowd toward the gap.
Shorter segments leave that assumption in place.

Modern’s optional [surface calculation in Python](assemblies.md)
resolves current around a tube as well as along it. It can estimate
copper heating and the effect of a [nearby dielectric block](dielectrics.md).

Take a two-wire feeder. With equal and opposite currents, the magnetic
fields of the two wires largely cancel at a distance. Put a
[wall closer to one wire](feeder-site.md#place-a-wall-beside-the-line).
The electric field polarizes the wall, and the wall acts back more
strongly on one wire. Now some current flows in the **same direction**
on both wires. This is common-mode current.

A [feeder above soil](feeder-site.md) gives another reason to follow
the power. Some of it enters the soil through fields that fade away
within a short distance of the wire. An observer far away misses that
energy entirely.

An [insulated dipole](insulation.md) poses a different question. The
plastic touches the metal. Where the insulation stops, the electric
field has to turn around its edge. For a straight, symmetric antenna we
can take a slice along the wire, solve for the field in the plastic
and the air, and rotate that solution around the wire axis to recover
the whole antenna.
