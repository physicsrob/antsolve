# A 1 m wire loaded by a 1 m dielectric cube

The loaded resistance around the first high-impedance peak remains an
open discrepancy in [test 2](../../../research/physics/dielectric-boundaries.md#tests-that-decide).
At 265.67 MHz our wire and volume-current calculation gives
**2173 − j537 Ω**. The filled FEM–MoM point in
[Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6)
is about **2410 − j472 Ω**. The last mesh change here is 2.23 Ω.
The complex discrepancy is 246 Ω. The paper compares two numerical
models and contains no measurements for this antenna.

## The geometry and the feed

The cube has $\epsilon_r=2$ and no loss. The 1 m long PEC dipole has
**diameter** 1 mm, is centered on a cube face and runs parallel to an edge.
We take the 1 cm distance from axis to face, leaving 9.5 mm of air.
The open-tube calculation retains axial currents uniform around each ring.

The paper specifies two wire segments and a lumped voltage generator.
[Model B without the wire](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=5)
uses 1,536 MoM unknowns at the same orders, compared with 1,547 in
Fig. 6. Two sixth-degree polynomial arms joined at the drive and vanishing
at their outer ends would give exactly $2(6+1)-1-2=11$ wire unknowns.
An [earlier MoM example by two of the authors, §III-D](https://www.engr.colostate.edu/~notaros/Papers/T-AP_Aug_2004.pdf#page=10)
uses a point generator on a wire segment. This motivates a center point
drive with sixth-degree arms, called **p6** below. The count does not
identify the original basis, wire kernel or voltage model uniquely.

## Representative frequencies

The [digitization](../figure6/) supplies the assumed frequency grid and
the filled-point readings. It also gives ranges for the dashed bare
curve. Each plotted component has approximately ±9 Ω reading uncertainty
at a horizontal uncertainty of ±0.6 MHz. Near a steep part of the curve
a frequency error also changes the expected ordinate.

| MHz | p6 bare (Ω) | p6 loaded (Ω) | Loaded point (Ω) | Last mesh change (Ω) |
| ---: | ---: | ---: | ---: | ---: |
| 147.67 | 78 + j27 | 97 + j97 | 98 + j93 | 0.24 |
| 196.83 | 258 + j482 | 300 + j591 | 301 + j611 | 0.84 |
| 255.83 | 1895 + j906 | 2148 + j196 | 2291 + j338 | 1.12 |
| 265.67 | 2424 + j317 | 2173 − j537 | 2410 − j472 | 2.23 |
| 275.50 | 2447 − j585 | 1744 − j1103 | 1973 − j1157 | 2.69 |
| 403.33 | 82 − j266 | 128 − j102 | 130 − j133 | 0.83 |

Each p6 bare component lies in its visible trace range. The bare resistance
at 147.67 MHz is obscured. Only at 147.67 MHz are both loaded components
within 9 Ω of the plotted centers. The three samples around the first
peak miss by much more than their mesh changes. At 403.33 MHz the real
part is close while the reactance differs by 31 Ω.

## How far the mesh check reaches

Each entry in [loaded.csv](loaded.csv) solves for both the wire current
and the field throughout the cube. A grid level $m$ uses $m$ intervals
per coordinate on a quarter of the volume, finer towards the source.
The eight trilinear functions per cell and three components give
$24m^3$ volume unknowns after using reflection symmetry.

| Level at 265.67 MHz | Loaded $Z$ (Ω) | $\Delta Y$ (µS) |
| ---: | ---: | ---: |
| 4 | 2240.29 − j501.04 | 19.58 + j148.12 |
| 6 | 2158.81 − j531.02 | 31.26 + j160.48 |
| 8 | 2172.32 − j534.78 | 28.50 + j159.89 |
| 10 | 2172.78 − j536.96 | 28.22 + j160.23 |

The sequence is nonmonotone. The change on the last step measures
observed sensitivity and cannot bound the remaining error. At level 10,
the bare value is $2424.45+j317.10$ Ω, so
$\Delta Z=-251.67-j854.07$ Ω. Always difference the **two admittances**
to get $\Delta Y$. Inverting $\Delta Z$ would give the wrong result.

**A projection error near the peak.** At fixed level 6 the
[256- and 512-mode projections](controls.csv) of the polynomial arms
give $2154.65-j538.94$ and $2157.77-j533.01$ Ω. Their complex errors
relative to the direct polynomial transforms are 8.95 and 2.25 Ω.
The table above uses the direct transforms. Increasing their cutoff,
quadrature and solver accuracy together changes $Z$ by less than
$2\times 10^{-6}$ Ω. In the 256-mode control, strengthening only the
wire-to-cube projection changes it by 0.014 Ω. Interpreting the
1 cm as metal clearance instead of axis distance shifts that same
control by 33.4 Ω. Across [loaded.csv](loaded.csv) integrated radiated
power agrees with accepted power within $1.2\times10^{-8}$ relative.

## Separating the drive and the dielectric

Hold the level 8 mesh fixed at 265.67 MHz. The other point drives change
the polynomial degree on both arms. The distributed drives average
current over the stated width and use unrestricted open-tube modes.

| Drive | Bare (Ω) | Loaded (Ω) | $\Delta Z$ (Ω) | $\Delta Y$ (µS) |
| --- | ---: | ---: | ---: | ---: |
| p4 | 2397 + j404 | 2201 − j475 | −196 − j879 | 28.45 + j162.04 |
| p6 | 2424 + j317 | 2172 − j535 | −252 − j852 | 28.50 + j159.89 |
| p8 | 2439 + j260 | 2152 − j574 | −287 − j834 | 28.51 + j158.98 |
| 10 mm | 2291 + j641 | 2284 − j238 | −8 − j879 | 28.46 + j158.30 |
| 47.62 mm | 1686 + j1154 | 2136 + j616 | +450 − j538 | 28.41 + j151.86 |

Even the **sign** of the resistance change depends on the drive. The
conductance change spans just 0.10 µS across this table, less than the
0.28 µS shift on the final p6 grid refinement. This makes conductance
particularly useful for comparing these cases. Check at each frequency.
At 147.67 MHz the two distributed feeds give far closer changes in
impedance, $18.8+j69.2$ and $17.5+j68.8$ Ω respectively.

An independent [zero-contrast check](slopes.csv) uses 275 MHz and
the two distributed feeds from [the bare-field study](../cube/ilic.csv).
At levels 4, 8 and 12 the larger of their two relative slope errors
falls from 5.37% to 0.362% to 0.0816%. This checks field projection
before any dielectric feedback.

**What remains open.** The controls have not reproduced the published
peak. A useful next comparison would hold the polynomial arms and point
drive fixed while replacing the volume discretization with an independently
refined boundary solution. Allowing circumferential currents would test
a separate approximation. Neither the figure nor this study identifies
the cause of the remaining difference.

## Reproduce

Run from the repository root with NumPy and SciPy installed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.ilic.test_ilic
python -m experiments.physics.ilic.study loaded > /tmp/loaded.csv
python -m experiments.physics.ilic.study controls > /tmp/controls.csv
python -m experiments.physics.ilic.study slopes > /tmp/slopes.csv
```

For a single frequency use `python -m experiments.physics.ilic.study loaded --n 26`.
The [method and checks](method.md) cover the wire projection, repeated
scattering, singular self interaction, reflection signs and power budget.
