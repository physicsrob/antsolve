# Four bare monopoles measured on finite disks

**Both the resistance and reactance followed the predicted ordering
on all four disks.** In particular, the largest resistance was on
the 300 mm disk and the largest reactance was on the 187 mm disk.

This is a separate physical check on the [finite-screen calculation](README.md).
It uses an uncoated rod, a different feed and a different laboratory.
It cannot establish the fixture, calibration or jacket of the historical
coated dipole.

## What was held out

[Hynes and Vaughan (2024), Table 2 and Fig. 8](https://doi.org/10.1029/2024RS008068)
describe a bare quarter-wave element at 599.6 MHz. They measured
multiple disk radii with a choked cable in an anechoic chamber.
We used all four disk sizes with 125 mm rod length and 0.5 mm radius
at that frequency. The [companion data](https://doi.org/10.17605/OSF.IO/PKE4B)
are analyzer exports. These Table 2 files are in the folder named
Figure7Data.

We knew the published study, the file metadata and the reference-plane
offsets. We froze the [protocol](bare-protocol.md) in 0089443 and
committed the [numerical predictions](bare.csv) in 855c6fa before
extracting the measured impedances. There is no fit to the amplitudes
or the phase data.

The [model](bare.py) uses a perfect rod, a zero-thickness PEC disk,
a shielded feed and a coax dielectric with assumed relative permittivity
2.1. Pin and wall radii are 0.625 and 2.095 mm, based on the example
proportions in the paper. The real disks were 0.8 mm copper sheet.
The model omits solder, ferrites, exterior cable and chamber reflections.
Here all results are **physical monopole impedances**.

## Direct comparison

| Disk radius (mm) | Predicted (Ω) | Measured with stated correction assumption (Ω) | Prediction minus observation (Ω) |
| ---: | ---: | ---: | ---: |
| 100 | 23.64 + j12.29 | 23.00 + j10.94 | +0.63 + j1.35 |
| 187 | 33.90 + j34.60 | 34.18 + j35.37 | −0.28 − j0.77 |
| 300 | 52.39 + j19.06 | 54.20 + j21.98 | −1.81 − j2.92 |
| 450 | 38.76 + j28.57 | 38.90 + j29.16 | −0.15 − j0.59 |

Taking differences from the 450 mm case, the worst resistance and
reactance discrepancies were 1.66 and 2.33 Ω. At the two extreme
radii refining the mesh changed complex impedance by less than 0.001 Ω.
Changing the feed pin to 0.5 mm radius while preserving the coax
radius ratio changed it by up to 0.083 Ω across the four disks.
The differences from measurement exceed these numerical and geometry
controls.

### Reference plane

The [extraction](holdout.py) interpolates complex $S_{11}$ between
599.5 and 600.0 MHz. It assumes a 50 Ω reference and uses
$Z=50(1+\Gamma)/(1-\Gamma)$. For the primary comparison it removes
a matched line by taking $\Gamma=S_{11}\exp(+2ikd)$ with free-space
phase velocity. The supplied signed correction distances are
1.9, 0, −3.0 and 0 mm in disk order. The source table leaves the sign
convention unstated.

| Treatment | Largest resistance error (Ω) | Largest reactance error (Ω) |
| --- | ---: | ---: |
| De-embed signed distance | 1.81 | 2.92 |
| Use analyzer plane | 0.38 | 2.82 |
| Reverse correction sign | 1.65 | 2.58 |

Both component orderings are unchanged across all three treatments.
The [four derived observations](measured.csv) retain each treatment.

## Replay

Use the standard library for the saved comparison. The forward models
use the same SciPy and PyTorch environment as the coated calculations.

~~~sh
python -S -m experiments.lab.screen.holdout
python -m experiments.lab.screen.bare .build/disk-study/bare.csv
python -S -m experiments.lab.screen.holdout --predictions .build/disk-study/bare.csv
~~~

To verify against the original files, fetch the four traces and offset
table into private storage. The extraction checks the SHA-256 digest of
each source before processing it.

~~~sh
raw=.build/disk-study/osf
mkdir -p "$raw"
for id in 66750e128dfe8900d7cb714c 66750e16993d1500fa0492ed \
          66750e147a556800dc07c5a8 66750e12993d1500f20493c4 \
          66750e19993d1500f5049702
do
    curl --fail --location "https://osf.io/download/$id/" --output "$raw/$id.csv"
done
python -S -m experiments.lab.screen.holdout --sources "$raw" \
    --write .build/disk-study/measured.csv
~~~
