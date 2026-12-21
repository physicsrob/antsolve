# Which NEC-Neo predictions would I build from?

I'd use NEC-Neo to choose between wire antennas, optimize a design
across a band and decide which cuts deserve a half-millimetre tolerance.
How much I'd trust a particular number depends on what I want the
antenna to do.

Suppose I have room for a three-element Yagi. I can fit five elements
if I double the length of the boom. Is it worth it?

For another 2 dB of forward gain, I'd build the longer antenna.
To keep a strong station behind me out of the receiver, the very same
simulation would have talked me out of it. And I'd have made the
wrong choice.

## What did the longer boom buy?

The US National Bureau of Standards (NBS) built and measured a series
of Yagis at 400 MHz. We reconstructed six from the published dimensions
and ran them through Modern, NEC-Neo's default solver. Here's what
changed between the two shortest.

![Going from three to five elements added 2.1 dB of forward gain on the range and 2.24 dB in Modern. The front-to-back ratio improved by 7 dB on the range and fell by 0.77 dB in Modern.](figures/yagi-comparison.svg)

**Forward gain.** NBS compared each antenna with a matched folded dipole.
The five-element Yagi [gained 2.1 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17)
over the three-element one. Modern predicted 2.24 dB. It ranked all six
antennas in the right order. Its gains were low on all six, by 0.29 dB
on average. NBS estimated its [gain accuracy at 0.5 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11).

**Front-to-back ratio.** How much stronger is a signal from straight
ahead than the same signal from directly behind?
[NBS measured](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=26)
8 dB on the short antenna and 15 dB on the long one. Modern gave
14.94 and 14.17 dB. Combine those ratios with the forward gains and
you can see what happened to the signal from behind. The range figures
imply a **5 dB drop**. The simulation predicts a **3 dB rise**.

Behind a Yagi, the fields from the elements largely cancel. A small
change in one field can make a big difference to what's left.
Modern warned about the closely spaced wires in the folded dipole.
We halved the length of the wire segments, tried two other spacings
and shortened the dipole, one change at a time. [All five models](validation.md#how-close-is-the-prediction-to-a-real-antenna)
picked the wrong winner. We left out the boom, matching hardware and
ground. We don't know what caused the discrepancy.

## So why optimize a Yagi with it?

Because I can change 26 dimensions at once, then try to break the
result before drilling a single hole.

Take the [14-element Yagi](yagi.md) in the README. We wanted to
suppress the **strongest lobe anywhere in the rear half of the
horizontal pattern**. A deep null at 180° is little comfort if
there's a big lobe at 160°.

NEC-Neo gave PyTorch the sensitivity of the rear pattern to every cut
and hole position. The optimizer used those gradients at just three
frequencies. We rounded the dimensions to whole millimetres, divided
the wires into shorter segments and checked 41 frequencies across
430–440 MHz. The worst front-to-rear ratio rose from **19.7 to 29.0 dB**
in Modern. [Fortran NEC-2](validation.md#a-complete-report-comparison)
put it at **18.9 to 25.8 dB** on the same two designs.

How much faith would I put in that 29 dB? We haven't measured the
redesign. We can check the same quantity on the six NBS antennas.
The README design has vertical elements, so its horizontal pattern
is perpendicular to the elements. That's the **H plane**. NBS mounted
its elements horizontally, so we want the dashed vertical pattern in
[the published plots](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=22).

![In order of increasing boom length, measured H-plane rejection was about 8, 14, 14, 17, 19 and 19 dB. Modern predicted 15, 11, 15, 18, 18 and 18 dB.](figures/yagi-sector.svg)

On the four longest booms, the largest difference was about 1.4 dB.
On the shortest it was nearly 7 dB. We can [read those plots](validation.md#how-close-is-the-prediction-to-a-real-antenna)
to about half a dB. Six antennas at one frequency give us no guarantee
for a seventh across a band.

How easily could I lose the improvement by misplacing a hole? We gave
both cut lists the same [32 sets of simulated cutting and drilling errors](yagi.md#cutting-and-drilling-errors)
of up to 1 mm. In Fortran the redesign still won all 32 comparisons
for rear rejection. Its median advantage was 5.9 dB. The smallest
was 0.92 dB. I'd pick the new cut list for a prototype. I wouldn't
put 29 dB on the spec sheet.

What about that half millimetre? In a [separate Yagi study](tolerances.md)
using NEC-2 compatibility mode, the gradients pointed to the first two
directors. We predicted that tightening just those lengths from ±1 to
±0.5 mm would halve the total variance in SWR at three frequencies.
In 256 simulated builds, Fortran NEC-2 gave a 49% reduction.

## Where the evidence is strongest

For straight, round wires with a well-defined feed we can solve the
same electromagnetic problem two quite different ways. In [eight
single-wire and paired-wire cases](galerkin.md#what-changed-the-decision),
Modern and an independent calculation agreed on feed impedance to
within 0.033% on the middle of three meshes. Both assume that current
flows lengthwise and spreads evenly around each wire.

How close do we get on a real antenna? In an [NBS experiment](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14)
one dipole transmitted while a second moved up and down to find the
strongest signal. Across 36 comparisons, Modern's average absolute
error in loss at the best height was **0.26 dB with horizontal dipoles**
and **0.75 dB with vertical ones**. The two largest misses were both
with vertical dipoles 30 m apart.

I'd use NEC-Neo to compare forward gain or study how mounting height
affects a link. I'd still leave wire to trim. On [a dipole measured
at Georgia Tech](https://www.hertel.us/publications/thesis.pdf#page=188), the first
resonance came out near 930 MHz. The measured curve put it near
948 MHz. Doubling the number of segments moved the estimate less
than 0.01 MHz.

## Can I trust a ladder line?

Model the feeder with [two actual wires](design.md#what-impedance-will-the-tuner-see).
Then current can flow partly in the same direction on both wires.
That's common mode, and it's one way the feeder itself can radiate.

On a lossless [doublet with ladder line](how-it-works.md), adding up
the radiation in every direction gave **1.62 watts out for every watt
in** with historical NEC-2. Modern gave one watt. Getting the power
right still leaves room for error at the feed. On a [measured dipole
with a two-wire feeder](validation.md#what-the-feed-measurements-tell-us), we set a
target before reading the graphs. We wanted the complex reflection
coefficient within 0.05. Four of five predictions missed it.

If common mode matters, include the return path and try a slightly
unbalanced drive. We replayed [Cambridge's measured signals](https://doi.org/10.17863/CAM.65674)
with equal and opposite drive. The median share of received power in
common mode was 8.5 dB higher in the fixture with a third, terminated
wire. A +2° shift on one input shrank the difference to 0.4 dB.
Those figures come from the measured transmissions. We haven't
reproduced the whole apparatus in NEC-Neo.

## Which details deserve the effort?

**Insulation.** Measure where it ends. On a [203 mm dipole](coated-dipole.md),
exposing 4 mm at each tip raised the predicted resonance by 9.4 MHz.
Exposing the same lengths at the feed lowered it by 0.34 MHz. The tip
change brought resonance almost exactly onto a published measurement
and made the agreement worse higher in frequency.

**Nearby materials.** Check the match as well as the tuning. A
[dielectric block inside a wire loop](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25)
lowered the measured resonance by about 9.4%. Modern predicted 9.5%.
Yet at one frequency near resonance the predicted conductance was
28.9 mS against 23.5 mS on the graph. At a fixed voltage that implies
about 23% more input power at that point. The curve is steep enough
that it matters exactly where you read the frequency.

**Low wires.** Use [Sommerfeld ground](design.md#which-ground-calculation)
and try plausible soils. Raising a [7.2 MHz vertical and its four radials](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2)
from 6 to 48 inches lowered feed resistance by 8.2 Ω in the field and
5.7 Ω in our reconstruction.

**Wires that almost touch.** Current can crowd onto the facing sides.
With the centres two wire diameters apart, the [ordinary wire model](galerkin.md#where-to-check-a-result)
overestimated line impedance by 6%. At 1.1 diameters the error grew
to 91%. More segments along the wire can't resolve current *around*
it. Use the [uniform line calculation](line-parameters.md)
or model [round conducting surfaces](assemblies.md#two-feeds-on-close-wires).

**Sheet metal.** The [patch equation in a NEC-2 deck](surfaces.md#which-surfaces-work)
assumes a closed body. On an open reflector about 43% of the power
went missing even after a ninefold increase in patches. For a thin
reflector use a wire grid or [model the sheet in Python](assemblies.md).

## One check to do on your own design

Suppose you want to run ladder line past a wall. Solve with the wall
and without it. Subtract the two feed impedances. Now divide the wall
into smaller pieces and repeat **both** calculations.

On a [7.1 MHz doublet](assemblies.md#compare-the-quantity-you-care-about),
the first refinement moved the input impedance by only 0.0076%.
The predicted effect of the wall moved by **13.6%**. Putting more
of the small pieces close to the feeder brought the last change in
the wall's effect down to 0.048%.

Does that effect matter? In our [insulated installation](insulated-doublet.md),
moving the wall 10 mm farther away changed the predicted reactance at
the tuner by 0.030 Ω. An extra 0.05 mm of insulation changed it by
14.6 Ω. We haven't measured this installation. If I were building it,
I'd measure the wire first.

[Design an antenna](design.md) ·
[How the solver works](how-it-works.md) ·
[Measurements and reconstructions](validation.md#how-close-is-the-prediction-to-a-real-antenna) ·
[NEC-2 compatibility](validation.md#does-it-reproduce-nec-2)
