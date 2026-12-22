# A dipole beside two different liquids

How much does the impedance change when we replace one dielectric by
another, leaving the antenna in place? A set of calibration certificates
gives us an unusually good test. The same dipole was used with two
liquids at each of three frequencies. We can also see how much the
result changed when the laboratory checked each antenna again.

The **2 mm container wall** is consequential. Including it in a separate
calculation moved the predicted complex impedance by **6.89 to 8.32 Ω**
across the six setups. Its effect on the predicted *change between liquids*
was at most **0.51 Ω**. This makes the change a better first target for
testing the dielectric response with incomplete knowledge of the apparatus.

The [Antsolve layered calculation](../wall/README.md) now includes the
same wall with the liquid, allowing the current around the tube to
vary. The mean error over six impedances fell from 13.71 Ω to 8.20 Ω.
The original Antsolve column below preserves the liquid-only wire model.

## What the instruments saw

The data come from the antenna certificates in [Appendix C of report
SE140626C38](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=51).
They concern the reference dipoles used to calibrate a test system.
We use only their feed impedances and the measured electrical properties
of the loads. We make no assessment of the device in the report.

The labels “head” and “body” refer to the laboratory's two liquid recipes.
The [six readings](measurements.csv) use the 2013 SPEAG measurements
transformed to the feed point. The `previous` column of the subsequent
check gives extra digits. Those digits help check transcriptions and
carry no accuracy claim. All six reconstructed $20\log_{10}|(Z-50)/(Z+50)|$
values agree with the original entries to 0.01 dB. The 2014 entries
differ by up to 0.15 dB. The paired data at each frequency share hardware.

| Dipole | Measured head εᵣ, σ (S/m) | Measured body εᵣ, σ (S/m) | Serial | Later check |
|---|---|---|---|---|
| [835 MHz](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=53) | 40.8, 0.94 | 54.0, 1.01 | 4d121 | [p. 59](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=59) |
| [900 MHz](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=62) | 40.9, 0.96 | 54.6, 1.04 | 191 | [p. 68](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=68) |
| [2450 MHz](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=87) | 37.9, 1.85 | 50.5, 2.01 | 737 | [p. 93](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=93) |

Use $\Delta Z = Z_\mathrm{body}-Z_\mathrm{head}$ in ohms. The two
calibration dates show that $\Delta Z$ itself varies. The later checks
do not give corresponding liquid properties. We have no way to assign
the difference to the instrument, operator, position or material alone.

| MHz | 2013 | 2014 check | Antsolve, liquid only | Independent, wall + liquid |
|---:|---:|---:|---:|---:|
| 835 | −4.95 − j1.73 | −2.46 − j0.78 | −3.45 − j2.27 | −3.73 − j2.19 |
| 900 | −3.53 − j1.14 | −2.41 − j0.87 | −3.56 − j1.99 | −3.85 − j1.89 |
| 2450 | −3.26 + j1.62 | −3.73 + j1.82 | −2.61 + j0.10 | −2.90 + j0.51 |

Both calculations get the direction of the resistance change and the
sign reversal of the reactance change. At 2450 MHz the measured change
in reactance exceeds both estimates by over 1 Ω on both dates.
The wall calculation misses the 2013 complex change by **1.30, 0.81
and 1.17 Ω**. The observed differences between campaigns are **2.67,
1.15 and 0.51 Ω**. These three repeats are valuable context for
interpreting errors. They give no statistical tolerance.

Absolute impedance is harder. At 2450 MHz with the first liquid,
the laboratory found **53.39 + j3.71 Ω**, Antsolve gave **36.01 − j9.57 Ω**
and the separate calculation with the wall gave **40.59 − j2.82 Ω**.
Even with the wall the absolute errors range from 4.24 to 14.60 Ω.
It would be premature to infer accurate absolute matching from the signs of
the changes.

## What we can reconstruct

We used the historical [IS/IEC 62209-1:2005, Table G.1 and Fig. G.1](https://law.resource.org/pub/in/bis/S04/is.iec.62209.1.2005.pdf#page=92)
for **nominal** dimensions. We could not establish the as-built lengths
of the three individual dipoles. The tip-to-tip lengths in order are
161, 149 and 51.5 mm. All have 3.6 mm diameter. Place each tube parallel
to the surface. The [distance is from the tube axis to the liquid](https://law.resource.org/pub/in/bis/S04/is.iec.62209.1.2005.pdf#page=82).
It is 15, 15 or 10 mm, as given in the certificates. For the tank
calculation reserve the last 2 mm of that distance for a lossless shell
with εᵣ = 3.7, as in the [reference calculation, Table H.1](https://law.resource.org/pub/in/bis/S04/is.iec.62209.1.2005.pdf#page=95).
This is a modeling assumption about the particular container.

The [actual antenna description](https://dlcdnet.asus.com/pub/ASUS/EeePAD/ME581C/Cer_CE_K015.pdf#page=54)
and mechanical drawing include a coax feed, soldered joint and a balun.
Some dipoles have tuning caps. We cannot identify their presence or
size from the certificate. Both calculations use an open-ended tube
with a uniform impressed field across its central 2 mm. We omit the
balun, end tuning, spacer, feed hardware and finite edges of the liquid
and tank. We chose no parameters by fitting the readings. The data were
visible before calculation.

## How we isolated the effect of the wall

1. [Antsolve](uncovered.py) treats the liquid as a homogeneous half-space
   starting at the **liquid** surface, using the Sommerfeld solution.
   The [12 calculations](uncovered.csv) use 12 intervals per arm and
   one across the driven region, then bisect them all. The largest
   impedance change was 0.094 Ω.
2. [A separate calculation](tank.py) expands the current in global
   modes of a round tube. With the wall removed its six refined results
   differ from Antsolve by **0.064 to 0.074 Ω**. This controls for the
   different numerical methods before changing the physical problem.
3. Add the shell to the same independent calculation. In the
   [reflected field integral](../../../experiments/galerkin/earth_reference.md)
   use the two-interface coefficient for each polarization, following
   [MIT's layered-medium formulation](https://ocw.mit.edu/courses/6-635-advanced-electromagnetism-spring-2003/be2e3d960ea741a50e6247c590739de2_Mar03.pdf)
   with $e^{+j\omega t}$. For air, shell and liquid indexed 0, 1 and 2,
   respectively, use $b_i=\sqrt{\epsilon_i-1+\mu^2}$ on the outgoing
   branch, $D_i=b_i$ for TE or $b_i/\epsilon_i$ for TM and
   $r_{ij}=(D_i-D_j)/(D_i+D_j)$. For thickness $d$ replace $r_{02}$ by
   $(r_{01}+r_{12}e^{-2jk_0 d b_1})/(1+r_{01}r_{12}e^{-2jk_0 d b_1})$.
   Shorten the air path accordingly. Check the coefficient separately
   by transforming the load through the film.
4. The [72 results](tank.csv) include two levels of integration and
   current refinement. Increase free-space modes from 256 to 512 and
   reflected modes from 40 to 64. Increase the axial spectral cutoff from
   4096 to 8192 and double angular and radial reflection orders.
   Impedance moves at most 0.0036 Ω for the nominal shell and at most
   0.013 Ω over all controls. The sum of power into air and across the
   shell, including evanescent waves, agrees with power at the drive to
   within $4\times10^{-14}$ relative. Both methods share the assumptions
   about tube current and drive.

## How much can other details matter?

In the shell calculation, moving both positions by 0.2 mm in either
direction changed $\Delta Z$ by at most 0.07 Ω. Using a 1 or 3 mm drive
changed it by up to 0.16 Ω. Additional [one-at-a-time controls](sensitivity.csv)
use the first numerical level. They illustrate the stated tolerances
without assigning a probability distribution.

| Perturbation | Largest change in Z | Largest change in ΔZ |
|---|---:|---:|
| Same length error of ±2% for each pair | 10.05 Ω | 0.26 Ω |
| Both liquid permittivities shifted by the same ±6% | 0.95 Ω | 0.10 Ω |
| Both conductivities shifted by the same ±6% | 0.46 Ω | 0.10 Ω |

If the two permittivities err in **opposite directions**, the change in
$\Delta Z$ reaches **1.84 Ω**. Opposite conductivity errors give up to
0.83 Ω. Calibration correlations and the actual feed construction matter
more to the interpretation than another decimal place of mesh convergence.
The next useful record would include as-built dimensions and material
measurements for both dates.

## Reproduce

Run from the checkout. Use the project environment for Antsolve and NumPy
with SciPy for the other two calculations. Each writes a CSV to stdout.
No measurement file needs to be downloaded to run the comparisons.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.liquid.uncovered
python -m research.validation.liquid.tank
python -m research.validation.liquid.sensitivity
python -S -m research.validation.check
~~~
