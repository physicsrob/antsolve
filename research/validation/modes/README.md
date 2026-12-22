# What happens to a balanced signal on two real wires?

The [Cambridge measurement archive](https://doi.org/10.17863/CAM.65674)
contains enough complex transmission measurements to synthesize a
balanced drive on two wires. A second fixture adds a third wire on one
side. This gives a physical example of unwanted conversion to common
mode, even with a carefully balanced source. We replay the
**measurements** here. A [separate comparison](../transitions/README.md)
tests predictions for the metal launchers and the effect of their
dielectric boards at 11 frequencies.

## The experiment

Tobias Schaich, Daniel Molnar, Anas Al Rawi and Mike Payne describe the
[apparatus and measured modes, Figs. 2, 3 and 5](https://arxiv.org/pdf/2103.10821#page=13).
Each line is 50 cm long. The bare copper diameter is 0.5 mm. The first
two wires are about 10 mm apart. In the three-wire fixture, the wires
are in one row with another 20 mm from the middle wire to the third.
The 10.5 mm setting in their separate simulation study should not
replace the nominal experimental spacing.

Each end has planar launchers. The experimenters connected two ports at
a time to a network analyzer and terminated every other port in 50 Ω.
The third wire therefore has matched loads in our balanced-drive
calculation. A floating wire beside a feed line is a different experiment.
The measurements retain the launcher response.

## A physical observable we can reconstruct

Read the S₂₁ entry **inside** each named Touchstone file. For example,
`Two_Wire_S31.S2P` supplies transmission from port 1 to port 3. The
two-wire transfer matrix, with rows for outputs and columns for inputs,
is

$$
 H = \begin{pmatrix} S_{31} & S_{32} \\ S_{41} & S_{42}\end{pmatrix}.
$$

Use rows 4–6 and columns 1–3 in the three-wire case. Drive
$(1,-1)/\sqrt{2}$ or $(1,-1,0)/\sqrt{2}$. For received waves $y=Hv$,
compute the common component of the first two wires as
$(y_1+y_2)/\sqrt{2}$. Divide its power by $|y_1|^2+|y_2|^2$.
This excludes power delivered to the third output. It measures a
fraction of the received pair power, independent of the overall gain.
It is neither a current on a particular span of wire nor a fraction
of the transmitted power that radiates.

[replay.py](replay.py) uses each recorded frequency from 50 MHz through
1 GHz (102 samples). We chose this band from the authors' discussion of
three-wire agreement and fixture size. The full files extend to 15 GHz.
The [complete output](diagnostics.txt) also reports the bands plotted
in the paper, up to 5 GHz for two wires and 2.5 GHz for three.

| Fixture | Median common fraction | 95th percentile | Median from reverse measurements | 95th percentile of absolute forward/reverse difference |
|---|---:|---:|---:|---:|
| Two wires | −46.38 dB | −34.70 dB | −46.86 dB | 6.64 dB |
| Third wire terminated | −37.83 dB | −22.97 dB | −36.48 dB | 6.29 dB |

The two medians differ by 8.54 dB before rounding. For a reciprocity control, use each
file's S₁₂ for that same path. The difference between forward and
reverse estimates matters when subtracting nearly equal voltages.
Preserve both. The data cannot tell how much conversion is due to the
launchers, wire geometry, support or sequential connections. The
percentiles describe variation over frequency, with no independence
assumption.

## How well balanced is the source?

The same measured files let us try a different source without touching
the wires. In [balance.py](balance.py), keep equal incident powers and
replace $(1,-1)$ with $(1,-e^{j\delta})$, normalizing both drives to
unit total power. Every other incident wave stays zero. The same phase
offset is used at every frequency. This is a sensitivity test. We have
no evidence that the original apparatus had a 2° error.

| Offset from opposite phase | Two wires | Third wire terminated | Difference of medians | Higher fraction with third wire |
|---:|---:|---:|---:|---:|
| 0° | −46.38 dB | −37.83 dB | +8.54 dB | 89 of 102 frequencies |
| −2° | −40.79 dB | −33.71 dB | +7.07 dB | 93 of 102 |
| +2° | −38.11 dB | −37.75 dB | +0.36 dB | 61 of 102 |

The same offset can reinforce or cancel the small common component
already present at the receiver. With the reciprocal readings, the
three differences are +10.39, +7.79 and +1.74 dB. The sensitivity to
source phase survives. The exact dB values depend on which measurements
we use. A model of two perfectly symmetric wires driven in perfect
opposition cannot reproduce the measured imbalance of the two-wire
fixture. To test a prediction of the absolute level, include the
launchers, terminations and feed balance.

## A reproducibility trap

The matrix printed in the [dataset description](https://www.repository.cam.ac.uk/items/31231488-051d-4828-a97f-b4daecca0125)
places sources in rows. To check a stored unit vector $v$ against the
paper's receive-row convention, compute
$\|Hv-(v^\mathrm{H}Hv)v\|_2/\|H\|_F$. This test ignores a common phase.
Using the following convention reproduces both sets of published modes
at all 1,601 frequencies.

* Use the receive-row matrix above. With two wires, the largest residual
  is $1.5\times10^{-15}$. Its transpose gives 0.059.
* With three wires, the stored first and third modes already satisfy the
  test. The second reaches 0.219. **Conjugate the second stored vector
  alone** and the largest residual across all three falls to
  $1.22\times10^{-15}$. Using the transpose then gives 0.211.
  This is an observed convention for matching the files. We do not know
  the cause. The received-power calculation uses the analyzer transmissions
  directly and requires no alteration of their phases.

A solver comparison should begin with the measured port convention and
the launcher and termination models. Compare the full transfer matrix,
the phase-independent overlap between normalized modes and the common
fraction. Near degenerate eigenvalues, compare the span of the modes.
Agreement with the authors' postprocessing alone is a data check.

## Closely related coated wires

[Molnar et al. (2021), Fig. 8 and Appendix C](https://pmc.ncbi.nlm.nih.gov/articles/PMC8317981/)
include measured transmission on two coated wires at 9 and 25 mm
separation. The conductor and jacket radii are 0.25 and 0.54 mm.
Their setup includes splitters, differential delay and launchers.
Interference minima depend on both propagation modes and on the phase
of the paths. Treating a transmission null as cable dissipation would
give a misleading loss estimate.

The [Dryad archive](https://doi.org/10.5061/dryad.nzs7h44qq) lists
`9mm_exp_data.txt`, `25mm_exp_data.txt` and six MATLAB files in its
[versioned file inventory](https://datadryad.org/api/v2/versions/97623/files).
Unauthenticated downloads were unavailable during this survey.
Only the inventory and paper were checked. The corresponding experiment
in [Schaich, Section 4.2, Fig. 4.10](https://api.repository.cam.ac.uk/server/api/core/bitstreams/79081e96-df7b-4172-9fac-924f4e24e8f1/content#page=113)
uses a similar apparatus. Treat it as related evidence. The material
models differ substantially.

| Calculation | εᵣ | Loss tangent | Copper conductivity |
|---|---:|---:|---:|
| Molnar et al. Section 2 | 2.54 | 0.0001 | 55.7 MS/m |
| Schaich Section 4.2 | 3 | 0.01 | 58 MS/m |

Resolve the actual cable batch and source of the properties before
interpreting loss. The [single-wire cutback](../cutback/README.md)
gives a more direct test of coating delay.

## Reproduce

Using NumPy and a checkout, run the following command. Omit `--fetch`
for an offline replay of a populated directory. Files are checked against
[the manifest](files.csv) before use. The raw files are kept outside Git.

~~~sh
python -m research.validation.modes.replay .build/cambridge-modes --fetch
python -m research.validation.modes.balance .build/cambridge-modes
~~~

Source credit for the measured transmissions and supplied mode vectors
goes to [Schaich, Molnar, Al Rawi and Payne, CAM.65674](https://doi.org/10.17863/CAM.65674),
licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The matrix checks, conjugation convention, synthesized input and numerical
summaries here are our transformations.
