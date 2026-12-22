# A measured sweep and eighteen rod configurations

[Hynes and Vaughan (2024), Sections 3.2.1 and 3.2.2](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2024RS008068)
give unusually complete dimensions for copper monopoles over finite disks.
Their [OSF archive](https://doi.org/10.17605/OSF.IO/PKE4B) contains complex
network analyzer exports. The folder numbering differs from the final paper.

| Archive | Paper | Use here |
|---|---|---|
| Figure6Data, measurementSweep.csv | Figure 7 | Broadband check on a single rod. The measurements were visible first. |
| Figure7Data, individual sweeps | Figure 8 and Table 2 | Four [125 mm rods compared previously](../../../experiments/lab/screen/bare.md) and fourteen [predictions checked against new traces](results.md) |
| Figure6Data, FEMsweep.csv | Figure 7 | Authors' simulation. Excluded from the experimental data. |

## Does the predicted match follow the measurement across the band?

The swept rod is **131.45 mm long with 1 mm radius**. Its ground is a
450 mm radius copper disk 0.8 mm thick. It was measured in an anechoic
chamber with an SMA feed. [trace.py](trace.py) checks the published
checksums and reads 1,601 complex samples from 100 to 1,500 MHz, spaced
by 875 kHz. There are 1,371 samples in the paper's 200–1,400 MHz window.
The smallest measured $|S_{11}|$ in that window is **0.216216 at 544.5 MHz**.

[broadband.py](broadband.py) predicts 13 analyzer samples roughly
100 MHz apart across that window, plus 18 from 520 to 579.5 MHz at
3.5 MHz steps. We chose that second grid with the measured minimum
already known. We did not move the model in frequency. Compare
the magnitude on each sample. Both minimum values on this selected
grid occur at 544.5 MHz. This does not establish agreement to 0.1 MHz.

| Quantity | Measured | Calculated |
|---|---:|---:|
| Smallest sampled reflection magnitude | 0.21622 | 0.21814 |
| First rising reactance zero on selected grid, +1.9 mm correction | 540.09 MHz | 538.08 MHz |
| Resistance there | 31.96 Ω | 31.47 Ω |

On the 13 widely spaced points the median absolute difference in reflection
magnitude was **0.00301**, with a maximum of **0.00966 at 400.125 MHz**.
On the 18 near the minimum it was 0.00103, with a maximum of 0.00615.
These are engineering differences on one measured sweep.

**A match minimum and a reactance zero answer different questions.**
The [authors' note](https://osf.io/download/66750dfc7a556800d607c7a8/)
specifies an extra reference distance of 1.9 mm. We assume a matched
lossless translation with velocity factor 1 and multiply Γ by
$\exp(4\pi jfd/c)$. This leaves its magnitude unchanged. Convert via
$Z=50(1+\Gamma)/(1-\Gamma)$ and interpolate between the adjacent
reactances. On the full measured grid +1.9 mm, no shift and −1.9 mm
give 540.14, 539.27 and 538.52 MHz respectively. Without an explicit sign
convention report all three.

### What the calculation includes

The [axisymmetric finite-element research model](../../../experiments/lab/screen/disk.py)
includes the coaxial aperture, both faces of a zero-thickness perfect
disk, diffraction around its rim and a perfectly conducting rod. It is
a separate fixture calculation. The production wire solver does not
inherit this accuracy. We assume a 1 mm pin radius flush to the rod,
outer wall inner radius 3.352 mm and lossless coax fill εᵣ = 2.1.
The ratio follows the earlier aperture study. The 1.25 mm pin variant
keeps that ratio fixed. The actual solder, substrate details, disk
thickness, chamber, ferrites and exterior feed cable are absent.

[All 93 predictions](broadband.csv) include impedance and power defect.
In a preliminary run at 1,399.375 MHz the existing mesh sized for
$2h/\lambda=0.435$ had a **3.32%** power imbalance at level 1 and
**1.02%** at level 2. We reduced the distance to the absorbing region
and its thickness in proportion to wavelength above that electrical
length, then used level 2 through 1 GHz and level 3 above it. The largest
relative power defect is now 0.285% on the nominal grid. The coarser
control reaches 0.398%. On this sweep, changing the mesh one level
changes reflection magnitude by about 0.00001 at most and changing the
pin by up to 0.00115. Neither control bounds the other fixture errors.

## Can we test a prediction made in advance?

Yes. [protocol.md](protocol.md) and the [metadata manifest](reserve.csv)
were committed in `a67eccc`. The [56 predictions](predictions.csv) in
`266651b` include one primary prediction and three controls for each
remaining Table 2 geometry. We also recorded [predictions from all
three solvers](extension.md) before reading the 14 new traces. The
[results and replay](results.md) give mean absolute reflection
magnitude errors of 0.03337 for NEC-2, 0.03337 for OpenNEC and
**0.01140 for Antsolve**. The wire grids in both NEC programs radiate
less power than they accept. These are related measurements from
one laboratory.

Across the fourteen geometries, the largest change in complex impedance
on refinement is 0.00124 Ω or less. Changing the aperture can move Z by
0.34 Ω. Replacing the table frequency by the filename frequency can move
it by **0.94 Ω**. The comparison retains both frequencies, including
the 855.6 versus 857 MHz group.

## Replay

Run from the checkout. The first command uses standard Python to fetch
[measurementSweep.csv](https://osf.io/download/66750dfb993d1500f50496ec/)
and the [authors' note](https://osf.io/download/66750dfc7a556800d607c7a8/).
It verifies both hashes. Omit `--fetch` to work offline.
The second scores the saved calculations. Neither command opens the
fourteen reserved files. To reproduce the calculations themselves,
use the last two commands with the project environment plus SciPy.

~~~sh
python -S -m research.validation.monopole.trace .build/disk-sweep --fetch
python -S -m research.validation.monopole.broadband --score .build/disk-sweep
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.monopole.broadband
python -m research.validation.monopole.predict
~~~
