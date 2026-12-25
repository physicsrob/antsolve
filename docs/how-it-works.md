# How Antsolve models an antenna

An antenna made of perfect wire, alone in free space with no loads,
must radiate every watt it accepts.
Here are two readings from the [same NEC-2 calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/log.md#ladder-line-on-a-doublet).

| Where we look | Power |
| --- | ---: |
| At the feed, from voltage and current | 114.62 µW |
| Far away, adding up radiation in every direction | 185.76 µW |

The original Fortran report says **100% efficiency**. Its power budget
subtracts the known losses from the input. We specified none.
Independently integrating the radiation pattern gives **1.62 watts
out for every watt in**.

The [antenna](../tests/fixtures/free/doublet.nec) is a 7.1 MHz
doublet. Two 10 m arms turn down into a 14 m parallel-wire feeder. The wires
are 2 mm in diameter and their centres are 50 mm apart. A 1 V peak source
drives the line at the bottom. Each leg connects to its own arm at the top.

Antsolve reproduces both readings in [NEC-2 compatibility mode](solver-interface.md).
Its default solver finds 179.19 µW at the feed and 179.19 µW
in the radiation. You can [repeat the power integral](diagnostics.md#integrate-a-deck-pattern)
using either solver's stored field samples. To see why the answers differ,
follow the current around one of those bends.

## What do we know about the current?

We know the frequency and the voltage at the transmitter. We don't know
how much current flows there, let alone ten metres up the line.
Current near the tip of an arm produces an electric field back at the feed.
The current at the feed helps determine what flows near the tip.
We have to find both together.

We do have one powerful constraint. Away from the source, **the total
electric field along the surface of a perfect conductor must vanish**.
If we guess a current, we can calculate the field it produces and find out
where our guess fails.

At one frequency the current at a given point has an amplitude and a phase.
Both fit into one complex number. Where more current flows into a short
stretch of wire than flows out, charge builds up and then drains away as
the cycle continues. The current and that charge both contribute to the
electric field. The calculation includes the travel time from every
part of the antenna to the point where we want the field.

This gives us an *integral equation*. The unknown current appears inside
an integral over the antenna. The field that comes out must cancel the
applied field along the wire. The hard part is that there are infinitely
many points where we could ask for that cancellation.

NEC-2 makes a physical approximation before it makes any cuts. On a
[thin round wire](https://www.nec2.org/part_1/section2.html) it assumes
current flows lengthwise and is uniform around each cross section.
The ordinary calculation puts that current on the wire axis and keeps
the radius in the calculation of the field at the metal. We now have
one unknown function of distance along a wire. We only test the field
in that direction.

## How NEC-2 turns a continuous wire into 25 equations

The **method of moments** replaces that unknown function with a finite
set of numbers. Its two choices are what shapes the current can take
and how to test the field equation. Those choices determine the columns
and rows of the matrix the computer solves.

![The doublet has 25 centre samples. One NEC-2 current shape extends over three segments of the right arm, reaching 0.168 of its peak at each neighbouring centre.](figures/how-it-works.svg)

### Each column describes the field from one current shape

NEC-2 divides the wire into straight segments. Within each segment it
writes current as a constant plus a sine and a cosine. Here $s$ is
distance from the segment centre, $\lambda$ is the wavelength and
$k = 2\pi/\lambda$.

$$
I(s) = A + B\sin(ks) + C\cos(ks).
$$

That looks like three unknowns per segment. But where two equal wires
join, the current and line charge must be continuous. Charge depends
on the slope of the current, so this constrains both the value of the
curve and its slope. At a branch, current flowing in must equal current
flowing out. Combining these [junction and end conditions](https://www.theremino.com/wp-content/uploads/files/nec2prt1.pdf)
leaves **one independent coefficient per segment** in this problem.

The green curve is one of the resulting building blocks, called a *basis
function*. Turn up that coefficient and the current changes on all three
highlighted segments. Turn up its neighbour and a second, overlapping
curve adds to the first. The solution is a sum of these shapes, each with
its own amplitude and phase.

To build one column, give one shape unit amplitude. Integrate the field
contributions from its entire length to each dot in the picture. Include
the dots on the shape's own wire. This *self-interaction* depends
strongly on the wire radius.

### Each NEC-2 row tests the field at one place

NEC-2 tests the field along the wire at the **centre of each segment**.
This is called *point matching*, or *collocation*. In the picture there
are ten test points on the arms, fourteen on the feeder and one on the
short driven segment at the bottom.

Take the first dot on the right arm. Its row contains 25 numbers, one
field contribution from each possible current shape. The weighted sum
must be zero. At the bottom dot, [the ordinary voltage source](https://www.nec2.org/part_3/cards/ex.html)
applies 1 V across 0.05 m. There the currents must produce an opposing
field of 20 V/m.

Solving the 25 equations gives 25 amplitudes and phases. Add the shapes
together and we can read off the current anywhere along the wire.

## Where did the extra 71 µW come from?

We can now recover both numbers at the top of the page.

* **At the feed**, 229.24 µA of the peak current is in phase with the
  voltage. Multiply by 1 V and divide by two to get the cycle average,
  **114.62 µW**. Dividing voltage by the full complex current gives the
  impedance, 202.8 − j918.5 Ω.
* **In the far field**, add the fields of all the currents in each
  direction, keeping their phases. Where they reinforce we see a lobe.
  Where they cancel we see a null. Integrate the resulting intensity
  over a sphere and we get **185.76 µW**.

The first segment of the right arm is 2 m long. Its test point is a metre
from the bend. Keeping the solved currents fixed, we can evaluate the
same thin-wire field at other places on that segment.

| Distance along the arm from the bend | Magnitude of the axial electric field | Target |
| --- | ---: | ---: |
| 1 m, the test point | Below 1 µV/m | 0 |
| 10 cm | 0.111 V/m | 0 |

The computer solved the row very accurately. The row said nothing about
the value at 10 cm.

Does that error matter? A field can be large but a quarter cycle out of
phase with the current, in which case it does no average work. So we
multiply the missed field by the current, account for phase, and integrate
along the wire. This puts the error in **watts**.

In this [calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/doublet_work.py),
the two arm segments next to the bends contribute **+71.11 µW**.
The other passive segments contribute +18.58 µW and the driven segment
contributes −18.55 µW. All [remaining terms](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/mesh/theory.md#an-accounting-identity-in-watts)
together are below 0.001 µW. These numbers tell us where the calculation
went wrong. There is no physical source at the top of the feeder.

That suggests an experiment. Give NEC-2 just two more equations.
Bisect one segment on each side. Keep the metal, frequency and source
unchanged.

| Where the two extra cuts go | Radiated power divided by accepted power |
| --- | ---: |
| Original 25 segments | 162.07% |
| At the outer tips of the arms | 162.09% |
| On the feeder just above the drive | 161.92% |
| On the feeder just below the bends | 161.92% |
| On the arms just beyond the bends | **144.89%** |

Moving a cut from just below a bend to just beyond it makes a large
difference. The best of these 27-segment models still violates
conservation of energy.

## How the default solver tests a whole stretch of wire

Keep the idea of overlapping current shapes. Now take one shape, use
it to weight the remaining electric field error, and integrate over
the whole stretch of wire that shape covers. Require the integral to
vanish. Repeat for each shape. Using the same shapes to represent the
current and to test the equation is called **Galerkin testing**.

The green curve in the figure gives the idea. The field near the peak
counts heavily, and the neighbouring segments count too. This weighted
integral is the *moment* in the name of the method. A point test puts
all the weight at a single spot.

Here is why the choice matters for power. The solved current is a sum
of the test shapes. If the field error has zero weighted integral
against each one, it also has zero weighted integral against their sum
with the right amplitudes and phases. That's the integral we need to
calculate work.

For this to help, the feed must use the same definition of work.
For a voltage spread uniformly over a length of wire, Antsolve uses the
**mean current over that length**. NEC-2 uses the current at the centre.
Splitting the driven segment in Antsolve preserves the span of the voltage.

### Why we put a box around the bends

Our first integrated wire calculation balanced power over the whole
antenna. Then we drew an imaginary one-metre cube around the two bends.
It contains perfect metal, air and no source. Average power can flow in
one face and out another. The net flow should be zero.

We calculated the flow through each face from the electric and magnetic
fields. This flow of energy per unit area is called the *Poynting
vector*. We added up its outward component over the six faces,
allowing for the places where wire passes through.

| Calculation on the same doublet | Excess power over the whole antenna | Net power leaving the cube |
| --- | ---: | ---: |
| NEC-2 | +71.14 µW | +73.09 µW |
| First Galerkin calculation | Less than 0.001 µW | **+60.78 µW** |
| Antsolve today | Less than 0.001 µW | **−0.69 µW** |

In the [first Galerkin calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/galerkin/flux.md),
errors elsewhere almost exactly cancelled the surplus at the bends.
A global power check had no way to tell us that.

Antsolve [places extra cuts near bends, branches and open ends](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#feeder-and-bends).
The original 25 segments become 72 internal intervals here. In a
separate test with 97 intervals either way, concentrating cuts near
the ends of the feeder brought a local imbalance down from 17% to 0.25%.

The [wire equation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#wire-equations)
also changed. Antsolve lets current fall to zero at the open rim of a
tube, corrects nearby interactions for the finite circumference and
keeps the coupling reciprocal at steps in diameter. Each pair of
intervals now involves two integrations, along the source and along
the receiving wire. Antsolve [evaluates parts analytically](solver-interface.md#how-the-default-solver-integrates-the-field)
to catch narrow peaks that can fall between numerical samples.

The remaining flow through the cube is about 0.38% of input power.
That measures a particular failure of energy conservation. It gives
no percentage bound on the error in the feed impedance.

## When the current needs another dimension

Bring the two wires closer. Current flowing up one leg and back down
the other tends to crowd onto their facing surfaces. The current on
the inside of a wire can now be very different from the current on
the outside **at the same distance along it**.

NEC-2 and Antsolve's ordinary wire solver have only one current to assign
at that distance. NEC-2's [extended thin-wire option](https://www.nec2.org/part_3/secii.html)
and Antsolve's radius correction both improve the field of the assumed
current. Neither gives the two sides independent currents.

In a [separate experiment on two straight tubes](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/physics/coupled/README.md#what-changes-on-a-10-m-line)
we left just 0.2 mm of air between 2 mm conductors. We kept the same
resolution along the line and changed what current was allowed to do
around the circumference. We inferred the characteristic impedance of
this 10 m open line from the way its input current changed with frequency.

| Current allowed around each tube | Inferred line impedance |
| --- | ---: |
| Uniform | 94.89 Ω |
| One extra shape, favouring one side | 63.56 Ω |
| Enough shapes to resolve the crowding | 53.39 Ω |
| Independent transmission-line calculation with the same drive width | 53.39 Ω |

The first three rows isolate one assumption in a research calculation.
The [ordinary Antsolve wire solver](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#closely-spaced-line)
gave 101.90 Ω on this test. Even with 401 intervals along each wire,
it has no way to represent current crowding.

Antsolve's [3D surface calculation](assemblies.md) in Python gives the
current both an axial component and a component flowing around the tube.
Both can vary with angle. It can also estimate copper loss from the
surface current when the metal is thick compared with the skin depth.
A smooth bend now has a physical radius, so the way you bend the wire
is part of the model.

## What if the two legs see different surroundings?

The original doublet has a useful symmetry. Swap the arms and reverse
the source, and the same solution fits. Measured in the same upward
direction, the currents on the two legs are equal and opposite.
Their sum vanishes.

An ideal [`TL` connection](https://www.nec2.org/part_3/cards/tl.html)
describes a line by what happens at its terminals. It gives a nearby
object no physical feeder wires to act on. NEC-2 can also model the
two wires explicitly, as we did at the start. In that case their
currents are free to become unbalanced.

Measuring the small part that flows the same way on both wires is
harder than measuring either current alone. In a [published test on
two rods](accuracy.md#current-on-parallel-rods), the two opposing
currents left about 7 mA per volt flowing together near the feed.
Moving a pickup loop from one side of a rod to the other changed the
calculated reading by more than 3 mA per volt. A current integrated
around the whole conductor has no preferred side.

### Put a wall beside the line

To build your own version, start with [two feed points and two arm
tips](insulated-doublet.md). You can move the wall while keeping the
wire spacing, bends and drive fixed.

![Looking down the two wires, one is closer to the wall. The wall mesh has more triangles near the feeder.](figures/feeder-wall.svg)

In [this version of the doublet](feeder-site.md), we round the turns,
drive a 40 mm span and place a finite dielectric panel 200 mm from the
nearer wire. The electric field polarizes the material. That polarization
produces a field of its own, which affects one leg more strongly than
the other.

Antsolve represents the wall by equivalent electric and magnetic currents
on its faces. These are a mathematical way to match the fields inside
and outside the dielectric. We solve for them **together with** the
currents on the metal, so the wall can change the current drawn from
the transmitter.

Over soil, halfway up the feeder, the two legs now carry a small current
in the same direction. This *common-mode current* is half their sum,
with both currents measured upwards. For a 1 V drive it is **2.15 µA**,
or **0.153%** of the opposing component at that height. A second
calculation that [fills the wall with 65,536 cells](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/panel_ground/README.md)
also gives 0.153% after rounding. This is one point on the line.
The peak could be elsewhere.

There is a useful way to challenge such a small prediction. Leave the
mesh in place and give the wall the electrical properties of air. It
should disappear. In [free space on our first mesh](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/panel/README.md),
the invisible wall shifted the impedance by 0.052 Ω. That was nearly
a tenth of the real signal, even though total power balanced.

### Follow the missing power into the soil

NEC-2 offers two models of [lossy earth](https://www.nec2.org/part_3/cards/gn.html).
The simpler one estimates reflection using the angle of a ray. The
Sommerfeld/Norton method accounts for the field of a source near
the interface. Antsolve honours the choice in the deck. With Sommerfeld
ground it can [integrate a spectrum of waves](ground.md#default-wire-reactions)
to calculate coupling between elevated wires.

On a [low horizontal dipole](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#horizontal-dipole-over-ground),
the reflection approximation missed the impedance by 12%. Doubling
the cuts changed the result by less than 0.01%. The largest impedance
error with Antsolve and Sommerfeld ground over the three test heights
was 0.056%.

The 3D surface calculation can also separate the power that reaches the
sky from the power entering flat, uniform soil. Some fields decay rapidly
with height in air. They never reach a distant observer, yet they can
drive currents in the soil and heat it. On a [doublet beside a metal
support](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/soil/README.md), about 20 mW of every
accepted watt entered the soil this way. Counting only radiation into
the sky and travelling waves into the soil would leave that power
unexplained.

### Wrap the dielectric around the wire

A jacket touching the conductor creates a new boundary right where
the field varies fastest. Antsolve can [solve that problem for a straight,
symmetric dipole](insulation.md). Rotating a single lengthwise slice
about the wire axis recovers the entire geometry. That lets us solve
Maxwell's equations on the slice, including the ends of the insulation.

![A lengthwise section shows an insulated pair of rods with a physical gap above a continuous tube with an applied voltage.](figures/dipole-section.svg)

Even with the same voltage, feeding two rods across an air gap
and applying a field to an unbroken tube are different experiments.
The gap model specifies the radius over which current crosses the air.

There is an important distinction between solving that model accurately
and predicting a measurement. In [one 500 mm dipole test](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/insulated/README.md)
two different numerical methods agreed to within two parts per million
on seven quantities. They used the same ideal source and insulation.

On a [203 mm dipole](coated-dipole.md) we can follow the resonance
as the plastic replaces air. It falls by **79 MHz**. The radial
electric field in the outer half of the arms accounts for most of
that change. Expose 4 mm at each tip and the predicted resonance
rises by 9 MHz, almost exactly onto the crossing in a
[1982 measurement plot](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43).
At 673 MHz the same change makes the error larger. A good fit
at one frequency would have told us the wrong story about the tips.

### What if both wires of the feeder are insulated?

Now bend the wire back on itself to make a feeder. Rotating a slice
no longer works. Each wire feels the field of its neighbour. Charge
in the insulation can vary both around a wire and along its length.
With the wires 50 mm apart, adding half a millimetre of insulation
to each one slows the wave on this line by
**about 3%**. We checked that twice, by [solving across the width of
the pair](line-parameters.md) and by [following the standing waves on
two different lengths of line](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/line/README.md).

![A continuous insulated doublet turns through four bends. One leg is closer to the wall than the other.](figures/insulated-doublet.svg)

For the [whole doublet beside the wall](insulated-doublet.md), Antsolve
follows the plastic around each bend. The electric field shifts charge
within the plastic. Where the plastic ends, some of that charge collects
on the tiny ring around the cut wire. On the 203 mm dipole, [blocking
charge on those rings](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/endfaces/README.md) changed
the predicted reactance by nearly half an ohm. A second approximation,
ignoring [propagation in the coating](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/dynamic/README.md),
moved it about as far the other way. Testing only the final answer
would have hidden how much each effect mattered.

The 3D calculation keeps those rings. For radiation and coupling to
the wall and soil, it represents the moving charge in a thin jacket
by an equivalent current on the wire surface. That approximation is
easiest to test on a straight wire, where we can [compare against the
complete field inside the plastic](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/axial/README.md).
The more difficult cases are tight turns, very close neighbours and
the place where a real feed connects.

It matters that the wall sees the insulated wires and the wires
see the wall. On this doublet with copper conductors, the panel
shifts the feed impedance by **0.55 Ω** with bare wire and by
**0.37 Ω** with insulation. Applying the first correction to both
antennas would overstate the wall's effect by nearly half.

## Which prediction would you build from?

Our strongest numerical evidence is for the current, impedance and
radiation of [straight circular wires with a well-defined feed](validation.md#straight-wires-and-ground).
For eight single and paired configurations the largest impedance difference
between Antsolve and an independent solution was 0.033% on the middle mesh.
Both calculations assumed the same ideal conductors and drive.

Be more cautious where a wire joins a broad metal surface. NEC-2
represents a closed conductor with patches and solves for two directions
of current on each patch using the magnetic field. In our [wire-on-box
tests](validation.md#beyond-nec-2), Antsolve's deck calculation still
radiated 1.5–4.8% too much power. Using these patches for an
[open sheet](surfaces.md#which-surfaces-work) left about 43% of the power
unaccounted for even with nine times as many patches.

The [Python surface formulation](bond.md) gives that current a physical
path. Cut a circular hole in the roof of the box and join the tube around
its rim. A small triangle on the tube and one on the roof now share a
common edge. The current leaving one triangle across this edge enters the
other. It can spread unevenly around the circumference. The same idea
connects a box to the edges of a hole in a finite ground sheet.

That sheet can matter more than a finer mesh. A 1.22 m square sheet
under a vertical rod is several wavelengths across at the high
end of [Mann’s experiment](accuracy.md#where-the-extra-detail-pays-off).
At the low end it spans only 0.37 wavelengths. The longest rod gave
38.17 Ω of equivalent dipole resistance. Antsolve gave about 80 Ω with
the usual infinite-plane image and 44 Ω with the square. The finite
sheet lets current reach an edge and lets energy escape below the
antenna. A finer mesh on the image dipole cannot introduce that edge.

Even very good agreement between two solvers can tell us little about
a particular measurement. We reconstructed six Yagis from [National
Bureau of Standards measurements](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=26).
Both solvers came within about 0.3 dB of forward gain on average. On the
three-element antenna both predicted about 15 dB front-to-back.
[The range measured 8 dB](accuracy.md#the-biggest-remaining-limitations).
The dimension table and the design chart differ by 13.5 mm on one
director. Using the chart length brings the prediction down to about
9 dB. The same change also brings the predicted H-plane beamwidth
from 89° to 75° against 72° measured. The report leaves the actual
length uncertain.

So start with the decision. Suppose you're deciding whether to widen a
feeder to lower the resistance at the transmitter. It's the **change in
resistance** that needs checking. On a [second doublet](diagnostics.md#checking-a-change-in-a-design),
widening the line from 100 to 101 mm lowered Antsolve's predicted resistance
by 0.178 Ω. Integrating the radiation independently gave the same change.
NEC-2 predicted an increase at the feed and a decrease from the radiation.

PyTorch can follow a change in a dimension through the matrix, the
solved currents and the fields. One backward pass can tell an optimizer
which way to move [26 dimensions of a Yagi](yagi.md#what-gradients-bought-us).
Either solver can give an accurate derivative of its own prediction.

Before cutting wire, keep each proposed design fixed and move only the
numerical cuts. Check that the direction of improvement survives. Look for a
second way to test the change that matters, just as we checked the
transmitter's reading by collecting the radiation.

---

[Run the doublet with either solver](solver-interface.md#change-one-choice) ·
[Check power around a bend](solver-interface.md#shared-measurements-and-mesh-checks) ·
[Original power and cut-placement calculations](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/doublet_work.py)
