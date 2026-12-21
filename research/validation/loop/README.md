# A wire loop around a solid dielectric

The same loop was measured empty, then with different blocks in its
opening. This is the closest experiment we found to the proposed wire
antenna beside a dielectric cube. The loaded antenna drives currents in
the dielectric. Their field acts back on the antenna, so the impedance
tests coupling in both directions.

**The strongest block moved the measured resonance down about 9.4%.
The reconstructed model gives 9.5%. It also predicts about 23% too much
conductance at one of the measured frequencies.** The two results belong
together. A design optimizer that only targets resonance could miss the
disagreement.

## Where the data came from

Pravit Tulyathan's [1976 Ohio State thesis, Section III](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=18)
gives the setup, [dimensions and materials](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=22)
and measured dots on separate conductance and susceptance plots.
[Ellingson (1990), Figs. 5–11](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1752665096835511&disposition=inline#page=30)
compares another calculation with the earlier measurements. Count one
campaign. The ferrite curves in the 1976 thesis are calculations only.

Let $x = L/\lambda_0$, where $L$ is the perimeter of the complete loop.
Frequency is proportional to $x$. We use the descending zero of susceptance
$B$ as a resonance landmark. Separately, take the highest **visible measured**
conductance $G$ sample on each plot. The reported $G$ and $B$ landmarks
can be at different frequencies.

| Load | Figure | PDF pages | Measured x near B = 0 | Shift from empty | Measured G sample | x of G sample |
|---|---|---|---:|---:|---:|---:|
| Empty | 3-2 | 20–21 | 1.092 | — | 7.20 mS | 1.099 |
| PTFE, εᵣ = 2.1 | 3-3 | 23–24 | 1.075 | −1.5% | 8.87 mS | 1.066 |
| Eccoflo-HiK, εᵣ = 10 | 3-4 | 25–26 | 0.989 | −9.4% | 23.48 mS | 0.990 |
| Split PTFE and HiK | 3-5 | 27–28 | 1.019 | −6.7% | 17.65 mS | 1.019 |
| Distilled water, smaller block | 3-6 | 29–30 | 1.032 | −5.5% | 15.75 mS | 1.034 |

### Reading a scan

[markers.csv](markers.csv) identifies 12 measured symbols. The four frame
corners, ticks at x = 1 and B or G = 0, and dot centers are in native pixels
from the top left of the embedded scan. Extract pages 20–30 using
`pdfimages -f 20 -l 30 -j thesis.pdf page`. Inspect the points **against
the dot legend**. The continuous line is the author's simulation. Part
of it is clipped on [Fig. 3-4a](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=25).

[read.py](read.py) corrects the slant of each frame and maps to the labeled
ticks. For the first two cases we interpolate between measured dots on
opposite sides of zero. For each remaining load there is a marker near
zero. Treat its x coordinate as a proxy. Decimal places make the extraction
repeatable. They do not describe measurement precision.

As a reading sensitivity, allow roughly one dot radius (8–10 pixels) plus a
few pixels for ticks and frame alignment. This is about ±0.012 in x and
±0.08 mS on the 10 mS plots or ±0.2 mS on the 25 mS plots. These are
illustrative reading allowances only. The PTFE shift is comparable with
uncertainty in the difference of two x readings. The HiK shift is much
larger. We lack the original analyzer errors, frequency grid and material
tolerances.

## From the apparatus to the model

* [Figure 3-1](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=19)
  shows a 3.02 × 1.51 inch half-loop on a four-foot square aluminium
  sheet. Wire is tinned copper, 0.032 inch diameter. The right end is
  fed by coax of inner and outer radii 1/16 and 3/8 inch. The other
  end is shorted to the sheet. The block stands on the sheet inside
  the loop. Its actual height is D1/2.
* The thesis already reports **complete loop admittance**. A perfect
  infinite plane allows us to mirror the half-loop and block and solve a
  free-space problem. The equivalent full loop has twice the monopole
  voltage at the same current. Applying another factor of two to the
  plots would be an error. Use $L = 12.09$ inches as labeled on the plots.
  Four times the rounded side length would give 12.08 inches.
* Center the square loop in the xz plane. The mirrored solid extends
  2.36 inches along x (D2), 1.02 along y (D3) and 2.60 along z (D1).
  Assume the PTFE and HiK blocks are lossless. The split case contains
  two contacting materials. The water case has D1, D2, D3 of 1.97,
  1.54, 0.75 inches and εᵣ = 78.05 − j3.74 at resonance at 25 °C.
  We leave these last two as measurement targets. They need an internal
  material interface or a description of the vessel and dispersion.
* [model.py](model.py) uses `Modern.prepare_surfaces` for a continuous
  flat square strip and, where applicable, a solid box. The open-tube
  model cannot make a closed round loop and the sheet solver requires
  a free edge. For wire radius $a$ take strip width $4a = 1.6256$ mm.
  This is a quasi-static approximation. [Keyrouz, Section 4.2.1](https://pure.tue.nl/ws/portalfiles/portal/3922928/774472.pdf#page=76)
  discusses its limits for a straight dipole. Its accuracy for this
  square and the nearby dielectric is unknown. A uniform drive directed
  up the middle of the right leg integrates to 1 V. The 3.175 mm span
  is an assumption based on the coax pin diameter. We omit the actual
  aperture, sheet edges, conductor loss, solder and surroundings.

## Testing two observables

[sweep.py](sweep.py) sees no measured ordinates. At each mesh it brackets
a rising reactance crossing and solves again at the secant estimate.
The last evaluation has an estimated residual step below 0.0001 in x.
[solves.csv](solves.csv) keeps every bracket and trial, including nonzero B.
The first mesh has one interval across the strip and a 4 × 2 × 4 subdivision
of the box. The second doubles the metal divisions and uses 6 × 3 × 6.
The third keeps the metal and changes only the dielectric to 8 × 4 × 8.
There is no third calculation for empty metal.

| Load | Coarse x | Medium x | Finer box x | Final shift | Modeled G at measured x | Measured G |
|---|---:|---:|---:|---:|---:|---:|
| Empty | 1.10047 | 1.09905 | — | — | 7.56 mS | 7.20 mS |
| PTFE | 1.07505 | 1.07123 | 1.07197 | −2.5% | 9.73 mS | 8.87 mS |
| HiK | 0.99743 | 0.99384 | 0.99429 | −9.5% | 28.86 mS | 23.48 mS |

For each dot [sample.py](sample.py) computes both components at **that
dot's own frequency**. Use only the column matching the plotted component
in [samples.csv](samples.csv). In particular, the measured HiK B point
is near zero at x ≈ 0.9893. There the modeled B is +6.86 mS. This part
of the curve is very steep. The estimated frequency-reading error can
move a dot through a substantial vertical range. The discrepancy of
5.38 mS in G at x ≈ 0.9901 is a comparison at the digitized abscissa.
It does not establish a 23% error in the true peak or the underlying solver.

As a control, changing only the assumed drive span from 1.59 to 6.35 mm
on the medium HiK mesh changed the last estimated crossing by less than
0.0002 and G there by less than 0.04 mS ([all trials](spans.csv)).
That control cannot substitute for the actual coax.

### Does the shape also agree?

After seeing the amplitude discrepancy we compared the two sides at a
fixed conductance of **10 mS**, a labeled level bracketed by visible dots
on both sides of the peak. This gives a width at a fixed level regardless
of peak height. [Four more measured markers](flanks.csv) give
the following linear crossing estimates. The model uses [solves at the
same four abscissas](side_samples.csv) and adjacent points from the
original bracket. [Additional evaluations](width.csv) resolve both model
crossings to within 0.05 mS of the target.

| Result | Rising through 10 mS | Falling through 10 mS | Width in x |
|---|---:|---:|---:|
| Measured graph | 0.9535 | 1.0242 | 0.0707 |
| Modern | 0.9644 | 1.0241 | 0.0596 |

The difference appears mainly on the low side. The width discrepancy
of 0.0111 in x is comparable to the reading allowance of **one** dot.
These data cannot establish a narrower physical bandwidth. An independent
calculation with a round loop and the coaxial aperture could separate the
geometry approximation from the dielectric response.

## Reproduce

Run from the checkout with the project Python environment. The first and last
commands only read the saved records. The others perform full surface solves
and write CSV with a header. Allow several minutes per sweep on one CPU.
The span controls and the additional shape check follow the main run.

~~~sh
python -S -m research.validation.loop.read
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.loop.sweep coarse
python -m research.validation.loop.sweep medium
python -m research.validation.loop.sweep fine --load ptfe
python -m research.validation.loop.sweep fine --load high
python -m research.validation.loop.sample
python -m research.validation.loop.sweep medium --load high --span-mm 1.5875
python -m research.validation.loop.sweep medium --load high --span-mm 6.35
python -m research.validation.loop.sample --flanks
python -m research.validation.loop.width --solve
python -S -m research.validation.loop.width
~~~
