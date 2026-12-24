# Why 4 mm of insulation matters at the tip

Take a 203.2 mm dipole, cover it in plastic and leave the ends flush.
Then expose 4 mm at each tip without cutting the wire. Antsolve predicts
that resonance rises **9.37 MHz**. Take the same amount of insulation
off at the feed instead and resonance **falls 0.34 MHz**.

Those two predictions explain why the ends matter so much on this
antenna. They also set a trap. Exposing the tips brings the calculated
resonance almost exactly onto a published measurement. Look a little
higher in frequency and the same change makes the agreement worse.

## How plastic changes the electrical length

The current in a dipole is large at the feed and falls to zero at an
open tip. Where current flows into a stretch of wire faster than it
flows out, charge accumulates. Half a cycle later the charge has
reversed. The largest charge concentrations occur near the ends.

Imagine holding that charge fixed. Close to the wire the electric
field points mostly out from the metal, and falls roughly as the
inverse of distance from the axis. In the plastic it is weaker than
in air by a factor of the relative permittivity. The same charge now
takes less voltage. The dipole has more capacitance and the electric
and magnetic contributions to its reactance balance at a lower
frequency.

There is a surprisingly good pencil-and-paper check. Assume that
current tapers to the ends like a cosine. Integrate the radial field
from the metal radius to the outside of the jacket. The reduction
in electric loading at fixed charge contains just the factor
$(1-1/\epsilon_r)\log(b/a)$, where $a$ and $b$ are the two radii.
For this wire the factor is almost exactly one.

| Calculation | Bare | Insulated | Drop |
| --- | ---: | ---: | ---: |
| [One cosine of current](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/balance/README.md) | 704.86 MHz | 626.82 MHz | 78.04 MHz |
| [Full field solution](insulation.md) | 702.13 MHz | 623.47 MHz | 78.66 MHz |

These numbers use the dimensions given by [Jiao, Jin and Shang, Fig. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6).
The metal radius is 0.315 mm, the jacket radius 1.850 mm and the
relative permittivity 2.3. We use a perfectly conducting open tube
and apply 1 V across a 2 mm span of continuous metal at the centre.
The jacket reaches the tips and covers the feed. Everything else is air.

## Where the 79 MHz comes from

![As permittivity rises from 1 to 2.3, resonance falls from 702.1 to 623.5 MHz. Successive quarters of the two arms account for 0.66, 9.68, 22.99 and 45.33 MHz of that drop.](figures/jacket-loading.svg)

Start with the jacket filled with air. Gradually increase its
permittivity and follow resonance as the fields redistribute. At each
step we can calculate how much each part of the jacket moves the
resonance. **The radial field accounts for 78.34 MHz and the axial
field for 0.32 MHz.** The outer half of each arm accounts for 87% of
the total. The very last 4 mm comprise just 3.94% of the arm but
carry 10.36% of its net charge by magnitude.

The bars describe what happens when the entire jacket changes
together. Stripping plastic changes the field at the new cut face.
We solve again for each actual cut.

| Insulation removed on each arm | Change from the flush jacket |
| --- | ---: |
| First 4 mm at the centre | −0.34 MHz |
| Last 1 mm at the tip | +3.05 MHz |
| Last 4 mm at the tip | +9.37 MHz |
| Last 8 mm at the tip | +16.07 MHz |
| A 50 µm air layer against the metal along the arm | +7.10 MHz |

The air layer displaces only about 1% of the plastic. It removes
dielectric where the radial field is strongest. A loose sleeve and a
bonded jacket can have the same outside diameter and different effects.

### Why the feed has the opposite sign

Write the admittance as $Y=I/V=G+jB$. The conductance $G$ determines
how much power the antenna draws for a given voltage. The susceptance
$B$ describes the part of the current a quarter cycle out of phase
with the voltage. Here resonance means the first downward crossing
of $B=0$. Peak conductance and minimum reflected power can occur at
different frequencies.

The applied voltage is our phase reference. At the tips almost all of
the squared electric field magnitude comes from the component a quarter
cycle out of phase with it. At the feed the applied field is almost
entirely in phase. In the [reciprocity calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/partition/method.md)
for the change in $B$, these two components enter with **opposite
signs**. At the 1 V drive the local derivative with respect to relative
permittivity is proportional to the integral of
$|\operatorname{Re} E|^2-|\operatorname{Im} E|^2$. Heating would use
the sum. That difference explains the sign reversal and why looking
only at current magnitude would lead us astray.

The [regional calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/partition/README.md)
follows 17 intermediate states including both endpoints. A separate
calculation using only the initial and final fields assigns 78.35 MHz
to the radial field. A third check replaces the volume mesh with
[integrals over the metal and dielectric boundaries](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/sheet/README.md).
Its resonance differs by about 0.001 MHz and its complex admittance
agrees within 0.00021 mS at eight frequencies. The surface calculation
also recovers the expected concentration of charge right at the rim.

## What did the experiment measure?

[Peters and Richmond, Figures 8 and 9 (1982)](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43)
show the Ohio State measurements beside a drawing of the antenna.
Richmond was an author of the [original 1976 study](https://doi.org/10.1029/RS011i001p00013).
The drawing gives the length as 8 inches and the **diameters** as
0.025 and 0.146 inches. Those dimensions give radii of 0.3175 and
1.8542 mm. Restoring them moves the calculated zero by just 0.08 MHz
to **623.55 MHz**.

The measured dots in the 1982 figures put the crossing near **633 MHz**.
[Burke's 1989 graph](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=53)
gives about 634 MHz. The measured stars in the 2001 graph give about
645 MHz. These are different printings of **one experiment**. A shift
estimated from 15 off-peak symbols predicts the horizontal displacement
of six withheld landmarks between 1982 and 2001 to 1.4 MHz RMS.
The [plot comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/registration/README.md)
cannot recover the instrument settings from the printed dots.

![The original and uniformly shortened dipoles both overpredict peak conductance. Scaling the model to match the zero makes the susceptance at 673 MHz more negative than the measured value.](figures/coated-dipole.svg)

The orange markers show what we could read from the 1982 scan.
The zero falls on a steep slope. Reading uncertainty alone gives
roughly 624–643 MHz for an interpolated crossing. Just above it
there is a much clearer discrepancy. At **673 MHz** the graph gives
**−4.73 mS**. The calculation gives **−6.29 mS**. Even allowing
each axis its full reading interval and adding 0.05 mS for numerical
error leaves a gap of 1.09 mS.

We solved at the [40 individual graph coordinates](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/eight/README.md).
Two of 16 conductance readings and nine of 24 susceptance readings
miss their intervals. The seven mesh checks moved the predicted
admittance by at most 0.00032 mS. A [published NEC-4.2 calculation](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
shows the same excess negative susceptance above resonance.

## Could the feed or the wire explain it?

* **Length and jacket ends.** Rescale the whole antenna to make the
  two zeros coincide. At 673 MHz the answer gets worse, reaching
  −6.46 mS. Exposed tips, a thin air layer and a lower permittivity
  can all raise the zero. [All seven tested shapes](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/eight/scale.csv)
  still miss two higher readings after allowing changes in scale.
* **Loss.** [Copper](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/resistance/README.md) moves
  the zero down by 0.22 MHz. The tested polyethylene grades move it
  by less than 1 MHz either way.
* **Coax.** A [model with a physical coaxial launch](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/coax/README.md)
  gives 623.38 MHz. Subtract an extra quarter inch of line when reporting
  the result and it reads 633.74 MHz. Subtract half an inch and it reads
  644.29 MHz. Both changes increase the error above resonance.
* **Ground plane.** A finite conducting disk changes the field returning
  from the rim. [Three disk radii](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/screen/README.md)
  shift the zero by −5.34, +2.96 and −0.56 MHz. A separate comparison
  with [measured bare monopoles](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/screen/bare.md)
  reproduced the ordering of resistance and reactance on all four
  measured disks.
* **An imperfect connection.** Even allowing 25 Ω series resistance,
  10 nH series inductance, 2 pF shunt capacitance and ±10% change in
  scale, [seven readings exclude every combination](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/terminal/README.md)
  within the numerical and reading allowances. Adding 0.147 mS to
  the vertical reading allowance admits a fit over the central band.
  That small margin matters because instrument uncertainty is unknown.

**We can explain the 79 MHz loading and the sensitivity to cuts.
We cannot assign the remaining historical discrepancy to a specific
cause.** We do not have the original paired readings, a description
of the actual cut faces or a calibration record. A more flexible
[passive circuit](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/causality/README.md) can describe
the plots with a small horizontal correction to one printing.
That leaves several physical explanations possible. Tuning the solver
to one printed crossing would throw away the more discriminating evidence.

## A measurement worth making

Keep one coax-fed wire connected to the same instrument and expose
the tip a few millimetres at a time. Measure complex reflection at the
**same frequencies** after every cut. The [proposed test](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/cut/README.md)
includes a drawing specification, 20 predictions and a way to cancel
any fixed linear feed network in the comparison. At 635 MHz the first
4 mm cut is predicted to change the reflection coefficient by 0.089 in
the complex plane. This prediction has yet to be measured.

To specify a different antenna in Python, see [Insulation and a physical
feed gap](insulation.md). For the derivations, raw predictions and
reproduction commands, see the [research record](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/README.md)
in the full checkout.
