# How accurate are NEC-2 and Modern?

**NEC-2 is already good at predicting forward gain on thin-wire arrays.**
On six Yagis measured by the US National Bureau of Standards (NBS), its
average error was **0.27 dB**. Modern, NEC-Neo's default solver, gave
**0.29 dB**. Both ranked all six antennas correctly.

**Modern made the biggest difference where current spreads out or crowds together.**
On a monopole attached to a metal box, it cut the average error in feed
admittance by about two thirds. On a two-wire feeder we could isolate
the benefit of letting the current move around each conductor. Modern can
also calculate how a solid dielectric or a wire jacket changes the antenna.

## What NEC-2 can predict

[NEC-2](https://nec2.org/other/nec2prt1.pdf#page=27) solves for currents
on thin wires and on the surfaces of closed metal bodies. Give it the two
wires of a ladder line and each can carry its own current. It can include
loads, networks, conductor loss and the fields reflected by real ground.
The same currents give the feed impedance, near fields and radiation pattern.

We ran double-precision Fortran NEC-2 and Modern on reconstructions of the
same antennas. These are **mean absolute errors against measurements**.
For a complex quantity we take the magnitude of the difference at each
point before averaging.

| Measured quantity | NEC-2 | Modern |
|---|---:|---:|
| [Forward gain](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17), six Yagis at 400 MHz | 0.27 dB | 0.29 dB |
| [Rejection of the strongest rear lobe](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=22), same six, H plane | ≈2.0 dB | ≈2.0 dB |
| [Minimum loss between dipoles](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14), 36 height scans | 0.56 dB | 0.50 dB |
| [7.2 MHz vertical](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2), feed impedance at three radial heights | 3.68 Ω | 2.23 Ω |
| [Dipoles above lossy liquids](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53), six feed impedances | 12.01 Ω | 13.75 Ω |
| [Feed admittance on a metal box](https://doi.org/10.1109/TAP.1987.1144172), 16 points | ≈14.1 mS | ≈4.4 mS |

NBS estimated its [gain accuracy at 0.5 dB](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11).
The 0.02 dB difference in average error is too small for that experiment
to distinguish the solvers. Close agreement can also hide a shared error.
On a [Georgia Tech dipole](https://www.hertel.us/publications/thesis.pdf#page=191)
the feed reactance crossed zero near 948 MHz. Both put it near 930 MHz.

## What Modern changes on the same antenna

### Less sensitivity to where the segments fall

NEC-2 checks the electric field along the wire at the center of each segment.
Modern [integrates it along the wire](how-it-works.md) and adds detail
near bends and open ends. That matters when a short feed joins a long wire.

For the dipoles and the vertical in the table, we let the segments
grow gradually away from the feed. On the NBS range, one dipole
transmitted while the other moved up and down to find the strongest
signal. Switching from eight graded segments per arm to eight *equal*
segments with the same 10 mm feed raised NEC-2's average error from
**0.56 to 1.12 dB**. Modern stayed at **0.50 dB**. The largest change
in any one prediction was 2.71 dB with NEC-2 and under 0.005 dB with Modern.

Change the *feed itself* and the comparison can reverse. Widening the
driven section on the vertical from 10 to 60 cm to make all vertical
segments equal gave **1.82 Ω** error for NEC-2 and **2.32 Ω** for Modern.
The actual feed hardware and soil profile are incompletely specified.

There is a separate check we can do without a range. A lossless antenna
must radiate all the power it accepts. On a [7.1 MHz doublet with ladder
line](galerkin.md#what-changed-the-decision), integrating the NEC-2
pattern gave 1.62 W per watt accepted. Modern gave 1.00 W.

### A wire attached to a metal box

When current reaches the foot of a monopole, it fans out across the
metal. Both solvers model this junction. Modern integrates the spreading
current over the nearby rectangular patches.

[Bhattacharya, Long and Wilton](https://doi.org/10.1109/TAP.1987.1144172)
measured a 60 mm monopole on a 100 mm cube. At one volt, the two graphs
give the current in milliamps in phase with the drive and a quarter-cycle
away from it. The dots are approximate readings from a published replot.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="figures/monopole-box-narrow.svg">
  <img src="figures/monopole-box.svg" alt="Center mounting. Modern follows the conductance peak much more closely. At 1140 MHz the measured susceptance is near zero, NEC-2 gives 23.1 mS and Modern gives 11.4 mS.">
</picture>
</p>

Across eight frequencies the mean distance from the measured complex
admittance fell from **22.1 to 6.7 mS** at the center and **6.2 to 2.0 mS**
near a corner. At 1140 MHz Modern gets the in-phase current within 1 mA
of the plotted value. It still predicts 11 mA of reactive current where
the measurement shows almost none.

## What Modern can model beyond NEC-2

Ordinary wire models in both solvers assume that current is uniform
around each wire. The [Python surface model](assemblies.md) lets it vary
around the circumference. It can also represent open sheets of metal.

[Iizuka and King](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=3)
measured admittance where two parallel brass tubes feed a dipole.
The tubes were 6.36 mm in diameter and 12.70 mm apart on center.
We converted the readings to the fraction of the voltage wave reflected
back down the line, including phase. Across five dipole lengths the
root mean square error in this complex reflection coefficient was
**0.147 with NEC-2**, **0.112 with Modern wires** and **0.089 with
Modern tubes**. An error of 0.05 means a 50 mV error in the reflected
wave for a 1 V incident wave.

The tube model also rounds the bends. To isolate the effect of current
crowding, we kept the tubes and bends identical and changed only the
allowed current distribution. The error fell from **0.117 to 0.089**.
Four of the five lengths improved.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="figures/feeder-current-narrow.svg">
  <img src="figures/feeder-current.svg" alt="On the 86 mm half-length model, simulated axial current density halfway down the line is 2.8 times as high on the facing surfaces. Allowing it to vary reduces reflection error at every length except the shortest.">
</picture>
</p>

*The green bands show simulated current density halfway down the line
with a 1 V drive and 86 mm from the center to each tip. The dots show
the error against the measured curve at each length. Smaller is better.*

**Solid dielectrics.** An [Ohio State loop](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25)
resonated about **9.4% lower** with a block of relative permittivity 10
inside it.
Modern solved for the polarization of the block and its effect on the
loop, giving **9.5%**. With PTFE, the smaller shifts were about 1.5%
measured and 2.5% calculated.

**Insulated wire.** For a [203 mm coated dipole](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43),
the first resonance was near **633 MHz** on the graph and **624 MHz** in
Modern's [cylindrical model](coated-dipole.md). The two overlap within
the uncertainty of reading that marker. Across the full curve, 11 of 40
readings fell outside the combined plotting and numerical allowances.

NEC-2 has no direct material model for either the block or the jacket.
Both require an explicit Python model in Modern. An existing deck
keeps its specified geometry and materials.

## The biggest remaining limitations

1. **Feeds and metal contacts.** The round-tube model missed our
   0.05 reflection target at four of five central readings. Moving the reporting
   plane one tube radius changed the prediction by as much as 0.099.
   On the box, a separate [power check](validation.md#beyond-nec-2)
   found up to 4.7% more radiation than input power. Treat efficiency
   at wire-to-patch junctions with particular caution.
2. **Deep nulls and rear lobes.** Going from three to five Yagi elements
   improved the [measured front-to-back ratio](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=26)
   from 8 to 15 dB. Both models predicted a decrease. The reconstructions
   omitted the boom, supports and matching hardware. The cause remains open.
3. **Materials and surroundings.** Both liquid models omitted a 2 mm
   tank wall. A [separate calculation](validation.md#how-close-is-the-prediction-to-a-real-antenna)
   puts its effect as high as 8.3 Ω. Getting resonance right can still
   leave the match wrong. Near resonance, the loaded loop gave about
   23.5 mS of conductance on the graph and 28.9 mS in Modern. We can
   [model an insulated feeder beside a wall over soil](insulated-doublet.md).
   The complete installation still lacks a measurement.

[Measurements, meshes and reproduction steps](validation.md#how-close-is-the-prediction-to-a-real-antenna)
· [How the solvers work](how-it-works.md)
· [Run in NEC-2 compatibility mode](solver-interface.md#change-one-choice)
