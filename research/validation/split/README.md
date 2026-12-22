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
* Antsolve uses the [round-wire loop](../roundloops/model.py). Hold fixed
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

## Measurements and predictions

| Observable | Measured | NEC-2 and OpenNEC | Antsolve |
|---|---:|---:|---:|
| Resonance decrease relative to each empty loop | 6.66% | 0% with the block omitted | 6.39% |
| Loaded resonance, perimeter in wavelengths | 1.01909 | — | 1.03045 |
| Conductance at 1.01851, mS | 17.65 | — | 17.22 |
| Susceptance at 1.01909, mS | ≈0 | — | +5.09 |

The measured and calculated resonance changes differ by 0.27 percentage
points. Each uses its **own** empty-loop resonance. Antsolve places the
empty resonance at 1.10078 and the loaded one 0.01137 above the
measured value. The latter discrepancy is comparable with the reading
allowance of 0.012, large enough here to move susceptance by several
millisiemens. The table keeps each component at its printed abscissa.

The [direct calculations](solves.csv) give these controls at the
conductance marker. The last column compares radiation integrated
over the full sphere with input power, with no adjustable loss.

| Block grid | Conductance, mS | Susceptance, mS | Radiation / input − 1 |
|---|---:|---:|---:|
| 4 × 2 × 4 | 17.057 | 5.971 | −0.225% |
| 6 × 3 × 6 | 17.217 | 5.318 | −0.061% |
| 8 × 4 × 8 | 17.071 | 5.512 | −0.038% |
| 6 × 3 × 6 with materials swapped | 15.196 | 4.118 | −0.057% |

Exchanging the materials moves the admittance by 2.35 mS. Refining the
block mesh moves it by 0.24 mS. The model resolves which material faces
the feed, but these numbers do not establish the last decimal of the
predicted resonance. The main mesh is the one fixed in the protocol.

## An independent test of the material response

Place two adjoining 40 mm cubes beside a 440 mm dipole at 300 MHz.
Begin with both cubes filled with air. Use a one-volt peak drive.
For the electric field $E$ of the bare dipole, Lorentz reciprocity
gives the slope of the input admittance with relative permittivity.
The time-average heating formula gives the slope of heat as the
loss factor $-\operatorname{Im}\epsilon_r$ increases. For each half
separately these are

$$
\frac{\partial Y}{\partial \epsilon_r}
 = j\omega\epsilon_0 \int_{V_i} E\cdot E \, dV,\qquad
\frac{\partial P_{\rm heat}}{\partial(-\operatorname{Im}\epsilon_r)}
 = \frac{\omega\epsilon_0}{2}\int_{V_i} E^*\cdot E \, dV.
$$

The first integral retains phase. Only the second conjugates a field.
The [volume check](variation.py) uses the field in the absence of the
block. It tests a different route to the [two derivatives](variation.csv)
than differentiating the assembled interface equations. Both routes
share the bare dipole solution. Increasing the volume rule from five
to seven points per axis changed either reference by less than two
parts in ten million.

| Cells along a cube side | Admittance slope error, near / far | Heating slope error, near / far |
|---:|---:|---:|
| 1 | 6.90% / 3.12% | 4.88% / 1.62% |
| 2 | 1.13% / 0.244% | 0.875% / 0.072% |
| 3 | 0.263% / 0.056% | 0.181% / 0.013% |

These are local derivatives at zero contrast. A [separate scattering
test](volume.md) uses a split cube with the same real permittivities
as the loop experiment and small specified losses. At the finest
resolutions the complex field patterns agreed within 0.25% and the
heat estimates within 1% of an independent volume calculation. A
lossless control isolates a source of apparent heat on coarse meshes.

## Reproduction

Use the workspace Python with PyTorch and a C++17 compiler. Keep one BLAS
thread. The script returns direct evaluations to standard output.

```sh
python -m research.validation.split.predict coarse/probe main/points main/zero fine/probe reversed/probe
python -m research.validation.split.variation
python -S -m research.validation.split.check
python -S -m unittest research.validation.split.test_check
```
