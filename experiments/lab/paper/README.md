# Ohio State's 8-inch insulated dipole

**One of the original authors published the dimensions alongside the
measurements.** [Peters and Richmond, *Radio Science* 17, 973–987
(1982)](https://doi.org/10.1029/RS017i005p00973) show the OSU conductance
and susceptance in [Figures 8 and 9, pp. 980–981](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43).
Figure 8 fixes the length scale that the [earlier search](../fixture/README.md)
had to recover from later accounts. The measured dots put the first
descending susceptance zero near **633 MHz**.

## What the authors specify

| Figure 8 quantity | Printed value | Converted value |
|---|---:|---:|
| Full length $L$ | 8 in | 203.2 mm |
| Metal diameter $2a$ | 0.025 in | $a = 0.3175$ mm |
| Outer diameter $2b$ of the insulated wire | 0.146 in | $b = 1.8542$ mm |
| Shell permittivity | $2.3\epsilon_0$ | $\epsilon_r = 2.3$ |

Thus $L/a=640$ and $b/a=5.84$ exactly at the printed precision.
[Burke, Fig. 14](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=53)
gives these ratios. Use the dimensions above for an OSU reconstruction.
[Jiao et al., pp. 6–7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6)
give radii of 0.315 and 1.850 mm after converting their diameters.
Preserve those separately when reproducing that calculation.

The sketch shows a central source and a sleeve ending at the wire ends.
The surrounding discussion at equation (31) treats radial polarization
in a finite insulating shell and cites [Richmond and Newman
(1976)](https://doi.org/10.1029/RS011i001p00013) for the method.
[Tulyathan's 1976 OSU thesis, p. 2](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=5)
likewise describes that model as terminating the insulation at the
wire ends. Its [reference 17](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=38)
identifies the 1976 paper. These are good grounds for a finite, flush
sleeve in a model. They leave the actual cut faces, stripped lengths,
feed gap and center connections unresolved. The buried antennas and
pulse source discussed after the example belong to a different problem.

## Reading the dots

The [table](peters_richmond.csv) contains 16 conductance and 24
susceptance readings. The legend attributes the filled markers to OSU
measurements. We excluded the solid calculation and kept each graph's
own abscissas. Some markers overlap the line. In particular, we omitted
a possible conductance mark at $L/\lambda \simeq 0.30$ where the trace
meets a tick. We kept the distinct lobe just under the conductance trace
near 0.61, the least certain retained marker.

| Landmark | $x=L/\lambda$ | Reading (mS) |
|---|---:|---:|
| Highest visible $G$ marker | 0.41672 | 15.594 |
| Next $G$ marker | 0.42872 | 14.722 |
| Descending $B$ | 0.41979 | +5.128 |
| $B$ closest to zero on this flank | 0.42909 | +0.015 |
| Following $B$ | 0.43954 | −3.453 |

For a free-space wavelength, $f=x c_0/L$. Linear interpolation of $B$
gives $x=0.42914$ (0.42268–0.43570) or 633.1 MHz (623.6–642.8 MHz).
The ranges describe **graph reading only**. The digits allow replay.
They carry no estimate of lab error or curvature between observations.
Avoid pairing nearby $G$ and $B$ markers to construct impedances without
a record of the actual sweep frequencies.

All 25 common points in the [1989 Burke reading](../fixture/burke.csv)
overlap the reading allowances in both coordinates. The largest absolute
differences are 0.00529 in $x$ and 0.111 mS. The two graphs strongly
suggest a common series. Count them as one experiment. The 1982 reading lies
about 1 MHz from Burke's 634 MHz and 12 MHz from Jiao's 645 MHz in the
[fixture comparison](../fixture/README.md). The graph-reading intervals
still overlap. The original instrument frequencies remain unknown.

## What a center-source symbol leaves open

A direct balanced feed and a half antenna over a conducting plane can
both produce plots labeled full-dipole admittance. Two other Ohio State
experiments illustrate what to look for in a fixture record.

* [Lekhyananda, OSU report 2648-1 (1969), ch. II](https://archive.org/download/DTIC_AD0692783/DTIC_AD0692783.pdf#page=10)
  measured half of a modified dipole over a plane, halved the measured
  admittance for the full antenna and used a short at the [mount
  aperture](https://archive.org/download/DTIC_AD0692783/DTIC_AD0692783.pdf#page=12)
  to set the reference plane. The radiators were brass rods.
* [Tulyathan, pp. 15–16](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=18)
  and [Newman and Tulyathan (1978)](https://archive.org/download/DTIC_ADA065130/DTIC_ADA065130.pdf#page=14)
  describe a coax-fed half-loop over a four-foot square aluminum plane.
  They plotted full-loop admittance and used a delta-gap source in the
  calculation. The thesis discusses calibration and reflections from
  the room and plane edges.

Neither experiment identifies the coated-dipole fixture. Leave the feed,
reference plane, wire stock, material losses and measurement uncertainty
as open questions. We could verify the [1976 NASA catalog
record](https://ntrs.nasa.gov/citations/19760038321) and [Burke's 1988
UCID-21301 record](https://www.osti.gov/biblio/5127641). We did not obtain
the full text of either or the original paired readings.

## Replay

From the repository root, run `python -m experiments.lab.paper.read_plots`
to regenerate the calibration in memory, check the committed CSV, compute
the crossing and compare the common Burke dots in order. The script uses
the [fixture calibration and rounding rules](../fixture/read_plots.py).
Opposite ticks constrain the shear of each scan. The reading allowances
add the maximum tick-fit residual, two pixels per axis and rounding.
They give $\Delta x=0.00521$, $\Delta G=0.119$ mS for Figure 8 and
$\Delta x=0.00623$, $\Delta B=0.112$ mS for Figure 9.

For an additional check, save the [OSU report 711964-7, December
1982](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf)
locally as `.build/osa124364.pdf`. Its SHA-256 is
`e4c06c9550856887b1db94f4d6e507890d535ec71658278db07684a20e8a0828`.

```sh
pdfimages -f 43 -l 44 .build/osa124364.pdf .build/peters
python -m experiments.lab.paper.read_plots --scans .build
```

The second check compares each manual center with the best local match
to a filled disk in the native scan, penalizing nearby strokes. The
largest displacement on either axis was one pixel for Figure 8 and two
for Figure 9. This checks the transcription against the ink. It cannot
resolve a merger between a marker and the calculated curve.
