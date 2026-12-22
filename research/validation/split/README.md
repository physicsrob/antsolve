# A square loop around two touching dielectrics

## Experimental setup

[Tulyathan, Fig. 3-5](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=27)
shows a 12.09 inch loop around two blocks side by side. The PTFE on
the left has relative permittivity 2.1. The material on the feed side
has relative permittivity 10. The two touch at the midplane. Use the
same full-loop admittance and image convention as the
[homogeneous experiment](../loop/README.md). The figures give the
total width, thickness and height as 2.36, 1.02 and 2.60 inches. We
assume equal widths from the drawing and lossless blocks.

Keep the [printed points](../loop/markers.csv) on their own abscissae.
Conductance is 17.65 mS at $x=L/\lambda_0=1.01851$. Susceptance is
essentially zero at 1.01909. Relative to the empty loop's 1.09176, the
resonance change is −6.66%. Allow for about 0.012 in reading each x.
The points were known before solving. The solid curve is the thesis
calculation and carries no additional measurement weight.

## Models

* The NEC-2 and OpenNEC versions of the unloaded wire have no input
  for a separate block. Their zero change with the block omitted is a
  control. We give no credit for an adjusted wire or artificial load.
* Modern uses the [round-wire loop](../roundloops/model.py). Hold fixed
  the 0.032 inch diameter, total arclength, bend radius twice the wire
  radius, and a 1/8 inch drive at the right. Mirror the half-loop and
  block in the conducting sheet. This idealizes the coax and the sheet
  edges. Specify a single [layered box](../../../docs/material-interfaces.md)
  with a shared face at x = 0. There is no intervening slit.
* Use the same settings as the homogeneous blocks. The main run uses
  6 × 3 × 6 subdivisions. Check 4 × 2 × 4 and 8 × 4 × 8 at the measured
  G sample. A second control swaps the materials, leaving feed and wire
  unchanged. Reverse-side loading tests model sensitivity. Do not select
  a side based on the match to the measured data.
* Bracket a rising reactance zero in 1.000 to 1.045 and solve afresh at
  secant estimates. Use the same empty result as the other round-loop
  comparisons. Test the full-sphere radiation integral on two angular
  grids and compare against accepted work, with **zero physical heat**
  for these materials. Report residual work even if it is positive.
  Numerical dissipation cannot be counted as dielectric heating.

The initial coarse control gave 17.06 + j5.97 mS at the G marker.
Its power deficit was 0.225%. We require further refinement before
using that mesh for the physical comparison.

## Reproduction

Use the workspace Python with PyTorch and a C++17 compiler. Keep one BLAS
thread. The script returns direct evaluations to standard output.

```sh
python -m research.validation.split.predict coarse/probe main/points main/zero fine/probe reversed/probe
```
