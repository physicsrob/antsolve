# Could wire loss explain the missing resonance shift?

**Ordinary copper moves the resonance down by about 0.22 MHz.**
The historical plots of the insulated dipole put it roughly 11 to
21 MHz higher than the perfect-conductor calculation. Neither the
loss of the wire nor the tested polyethylene grades bridge that gap.

Use the [203.2 mm reconstruction](../fixture/README.md) in air.
The metal radius is 0.315 mm, the insulation ends flush with each
tip at 1.850 mm radius, and the nominal relative permittivity is 2.3.
Impress 1 V peak along 2 mm of continuous metal at the centre.
The voltage span, flat end faces and [material cases](materials.md)
are modelling choices. The historical specimen, feed geometry and
reference plane remain uncertain.

## What changes the zero of susceptance?

These [predictions](scores.csv) use the first descending zero of
$B$ in $Y=G+jB$. Shifts are relative to the perfect solid rod.
The extra digits compare calculations on the same geometry.

| Case | MHz | Shift in kHz | G there in mS |
| --- | ---: | ---: | ---: |
| Open perfect tube, earlier geometry | 623.469 | +77 | 17.010 |
| Perfect solid rod | 623.392 | 0 | 17.011 |
| Copper rod | 623.169 | −223 | 16.919 |
| Double the complex copper impedance | 622.945 | −446 | 16.828 |
| Perfect rod, insulation loss tangent 0.0003 | 623.394 | +3 | 17.003 |
| Perfect rod, dispersive polyethylene | 623.401 | +9 | 17.006 |
| Copper and dispersive polyethylene | 623.177 | −215 | 16.914 |
| Copper, alternate polymer starting at 2.26 | 624.323 | +931 | 16.860 |
| Copper, alternate polymer starting at 2.325 | 622.487 | −905 | 16.943 |

**Grade and dispersion have different scales.** In the nominal
[relaxation model](inputs.csv), real permittivity falls by only
0.00013 across 531–752 MHz. As a separate stress test, impose
the entire [NPL example](materials.md#the-dielectric) of a 0.006
decrease across 1 MHz–100 GHz at the single 623.47 MHz probe.
This raises B by 0.068 mS, equivalent locally to a +0.17 MHz shift.

## Where the watts go

At 623.47 MHz, the [calculated current](current.csv) about halfway
along each copper arm is $0.742-j0.062$ times the terminal current.
The current on the perfect rod gives an effective length of 108.1 mm
for heat. For the change in terminal impedance, the corresponding
length is $107.2-j12.7$ mm. The [two integrals](method.md) weight
current magnitude squared and complex current squared respectively.

| Copper effect at 623.47 MHz, lossless insulation | Result |
| --- | ---: |
| First-order change in feed impedance | $0.39604+j0.31095$ Ω |
| Solve again with the impedance on the entire metal boundary | $0.39627+j0.31090$ Ω |
| Resistance inferred from copper heat alone | $0.35754$ Ω |

The changed current also changes radiation. Equating the whole increase
in input resistance to heating would overstate the loss. With copper
and nominal dispersive insulation [together](probes.csv), 8.442 mW
enters the antenna. About 8.389 mW radiates, 51.0 µW heats the wire
and 2.4 µW heats the polymer.

**A steel centre need not make the RF loss large.** One RG-59
construction uses copper over steel. At this frequency copper skin
depth is 2.65 µm. A continuous 18.9 µm copper layer, a plausible
proportion for a coaxial centre conductor, gives a surface impedance
within 4.9 parts per million of solid copper for
[any passive backing in the radial model](method.md#how-much-can-the-steel-matter).
Halving that thickness raises this bound to 0.61%. These conclusions
require an intact coating. Contact resistance and exposed steel at the
feed are separate effects.

## Both sides of the resonance

Compare each graph marker at its own $x=L/\lambda$. A horizontal
reading error can change B markedly. These four examples use the
marker centres, with predictions and observations in mS.

| Jiao marker | Observed | Perfect rod | Copper and dispersive polymer |
| --- | ---: | ---: | ---: |
| G at 0.39385 | 4.64 | 8.32 | 8.38 |
| B at 0.42923 | +5.15 | −3.39 | −3.41 |
| G at 0.44825 | 12.84 | 8.89 | 8.83 |
| B at 0.46566 | −4.87 | −5.81 | −5.78 |

Across the [central reading boxes](residuals.csv), copper plus the
nominal dispersive polymer misses 11 of 14 Jiao markers and 13 of 16
Miller and Burke markers. RMS errors in G and B are 2.65 and 4.08 mS
on the first graph and 1.81 and 2.73 mS on the second. These are two
readings of the same experiment. Both use the specified metric dimensions
here, including on the older graph that gave slightly different ratios.
Graph-reading allowances omit laboratory uncertainty.

The most useful new measurements would be the same wire bare and
insulated, with the actual tip exposure, dielectric sample, connector
and feed reference plane recorded. Fitting a conductivity to one
plot would not explain the disagreement on both shoulders.

## Reproduce

The archived replay uses only the standard library. New field solves
need NumPy and SciPy and stay outside the installed solver.
See the [protocol](protocol.md) and [numerical checks](method.md#checks).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B -S -m experiments.lab.resistance.compare
python -m unittest experiments.lab.resistance.test_resistance
python -m experiments.lab.resistance.study metal probes sweep refined crossings
python -B -S -m experiments.lab.resistance.compare --write
~~~
