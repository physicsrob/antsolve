# A quieter rear pattern for a 70 cm Yagi

A deep null at 180° is useful when you know exactly where the interference is coming from. Move the interferer off that bearing and the next lobe matters. For this design we want low response **everywhere behind the antenna**, from 90° to 270° in the horizontal pattern, across 430–440 MHz.

We started with the [14-element, 50 Ω Yagi by Martin Steyer, DK7ZB](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm). In the model it has 16.66 dBi forward realized gain and a 1.07:1 SWR at 435 MHz. We kept its 3 m boom and 4 mm rods and changed the lengths and drilling positions.

## Cut list

Run `python examples/yagi_rejection.py` from the source directory after [installation](../README.md#install-and-run-the-optimizer). The [script](../examples/yagi_rejection.py) starts at the published dimensions and prints the right-hand columns below. You can also run the [original geometry](../examples/yagi-dk7zb.nec) or the [redesign](../examples/yagi-default.nec) in a NEC-2 program.

All dimensions are in **millimetres**. Measure positions from the reflector and lengths from tip to tip. The driven element includes a 12 mm centre gap. The two arms of the redesign are **163 mm each**.

| Element | DK7ZB position | DK7ZB length | New position | New length |
| --- | ---: | ---: | ---: | ---: |
| Reflector | 0 | 336 | 0 | 339 |
| Driven | 140 | 324 | 146 | 338 |
| Director 1 | 198 | 306 | 194 | 317 |
| Director 2 | 355 | 301 | 332 | 304 |
| Director 3 | 585 | 295 | 564 | 296 |
| Director 4 | 840 | 292 | 820 | 293 |
| Director 5 | 1105 | 288 | 1080 | 290 |
| Director 6 | 1380 | 286 | 1361 | 287 |
| Director 7 | 1655 | 284 | 1646 | 287 |
| Director 8 | 1935 | 283 | 1908 | 286 |
| Director 9 | 2215 | 283 | 2197 | 276 |
| Director 10 | 2490 | 284 | 2507 | 282 |
| Director 11 | 2760 | 286 | 2750 | 285 |
| Director 12 | 2980 | 283 | 2980 | 266 |

We reconstructed the original from the 4 mm column of the published table. The [construction notes](https://dk7zb.darc.de/PVC-Yagis/PVC-details.htm) suggest 10–12 mm of insulation between the two driven halves. We used the same 12 mm voltage source span in both models. The vertical elements are perfect conductors in free space. The beam points along +x. The boom, mounts, feed line and choke are absent from the electrical model. These are simulated dimensions for that model. We haven’t measured a prototype.

The [tolerance study](tolerances.md) applies the same optimization tools to a separate cut list in NEC-2 compatibility mode. The two directors identified there apply to that geometry. See [cutting and drilling errors](#cutting-and-drilling-errors) below for this design.

## What changed across the band

We took the rounded dimensions, requested 23 segments per element and calculated the horizontal pattern every 250 kHz with Antsolve. Here are five of the 41 frequencies. Each pair goes from the original to the redesign.

| Frequency | Front-to-rear, dB | Forward realized gain, dBi | SWR on 50 Ω |
| ---: | ---: | ---: | ---: |
| 430 MHz | 23.09 → 28.96 | 16.33 → 16.28 | 1.20 → 1.33 |
| 432 MHz | 22.34 → 30.92 | 16.48 → 16.42 | 1.17 → 1.34 |
| 435 MHz | 22.20 → 31.61 | 16.66 → 16.53 | 1.07 → 1.38 |
| 438 MHz | 21.38 → 31.10 | 16.59 → 16.50 | 1.29 → 1.35 |
| 440 MHz | 19.73 → 29.11 | 16.11 → 16.38 | 1.72 → 1.13 |

At 435 MHz the match gets worse and rear rejection still improves by 9.4 dB. Front-to-rear ratio is forward gain at 0° minus the largest gain from 90° through 270°, in dB. Mismatch cancels in this ratio. A simple 0° versus 180° check would miss a stronger off-axis lobe.

The [figure](../README.md#example-suppressing-the-rear-lobes-of-a-14-element-yagi) uses unrounded gains. Each polar trace has 0 dB forward and a floor at −40 dB. The [plot generator](figures/generate_rejection.py) draws one point per degree. To include mismatch in forward gain, compute `ρ = |(Z − 50)/(Z + 50)|` from the impedance in ohms and add `10 log₁₀(1 − ρ²)` to forward gain in dBi.

**Does another solver agree?** The [Fortran NEC2DX comparison](validation.md#a-complete-report-comparison) used the same two files. Its lowest front-to-rear ratio rose from 18.93 to 25.79 dB, both at 440 MHz. Antsolve puts the new minimum at 430 MHz. Fortran predicts a minimum realized gain of 16.27 dBi and a maximum SWR of 1.44:1 for the new geometry. Both solvers clear the three search targets on this mesh. We have no measurement that decides between their predictions.

We also checked how well the model predicts the [rear lobes of six
Yagis measured on a test range](#rear-lobes-on-the-range).

## Rear rejection with an offset mast

At 440 MHz, adding a hypothetical mast to the rounded redesign raises simulated SWR on 50 Ω only from 1.13 to 1.20. Yet **front-to-rear rejection falls from 29.11 to 21.69 dB**. The strongest response in the rear half-plane shifts from 180° (directly behind) to 90° (straight off the side). Forward realized gain drops from 16.38 to 16.13 dBi.

With the mast, both designs reach their lowest rejection in the 41-point sweep at 440 MHz, with 17.47 dB for the DK7ZB model and 21.69 dB for the redesign. Comparing band minima, the redesign improves on the original by **4.22 dB** with the mast and **9.23 dB** without it.

We added an electrically isolated, open-ended, perfectly conducting pipe 20 cm to one side of each free-space model. We omitted the boom, earth, bracket and cable. The offset breaks mirror symmetry, so we sampled the full rear sector in 1° steps.

Look straight ahead (+x) with +z up. Left is +y. At 440 MHz, moving the mast from left (y = +0.20 m) to right (y = −0.20 m) mirrors the redesign’s pattern. Rejection improves by 8.28 dB at 90° to your left but drops by 8.18 dB at 150° to your left. These figures compare total power in both polarizations with straight ahead. SWR and gain at 0° and 180° stay the same.

To repeat the 440 MHz check, run Python from the repository root with Antsolve installed and a C++17 compiler on Linux or macOS.

```python
import torch
from antsolve.design import Point, mesh_for, solve, wire
from examples.yagi_rejection import POSITION_MM, LENGTH_MM, mesh, yagi
from examples.yagi_mast import REDESIGN_X_MM, REDESIGN_LENGTH_MM

redesign = torch.tensor([REDESIGN_X_MM, REDESIGN_LENGTH_MM], dtype=torch.float64)
angles = [0, *range(90, 271)]
base_mesh = mesh(23)
counts = dict(base_mesh.counts, mast=(48,))

def check(label, dimensions, mast_y=None):
    x, lengths = dimensions
    rods, feed = yagi(x, lengths)
    case_mesh = base_mesh
    if mast_y is not None:
        rods["mast"] = wire(
            Point(1.490, mast_y, -1.50), Point(1.490, mast_y, 0.10), radius=0.020
        )
        case_mesh = mesh_for(rods, feed, counts=counts, round_orders={"mast": 1})
    beam = solve(rods, feed, mesh=case_mesh, frequency_hz=440e6)
    gain = beam.gain(azimuth_deg=angles, elevation_deg=0).flatten()
    rejection = 10 * (gain[0] / gain[1:].max()).log10()
    z = beam.impedance_ohm
    rho = abs((z - 50) / (z + 50))
    swr = (1 + rho) / (1 - rho)
    print(f"{label}  {rejection:.2f} dB, SWR on 50 Ω {swr.item():.2f}")
    return 10 * (gain[0] / gain).log10()

check("DK7ZB+pipe", (POSITION_MM, LENGTH_MM), +0.20)
check("redesign alone", redesign)
left = check("redesign+pipe left", redesign, +0.20)
right = check("redesign+pipe right", redesign, -0.20)
for angle in (90, 150):
    i = angles.index(angle)
    print(f"Rejection {angle}° to your left with mast left {left[i]:.2f} dB, "
          f"mast right {right[i]:.2f} dB")
```

Change `440e6` to `430e6` in the snippet to see the preferred mast side reverse at both bearings. Moving the mast from left to right at 430 MHz reduces rejection from 23.6 to 22.0 dB at 90° to your left and increases it from 24.3 to 38.0 dB at 150° to your left.

The installation guide models a separate [all-tube Yagi with a metal boom and mast](installed-yagi.md#a-larger-beam).

## What gradients bought us

We timed two searches for a design with **at least 25 dB of rear rejection, at least 16 dBi of forward realized gain and SWR at most 1.5:1** at all three optimization frequencies. A trial evaluates one set of dimensions at all three frequencies. We check the unrounded values and stop the timer at the first qualifying trial, including any gradient calculation. These times cover the search up to that point, before rounding or the 41-frequency check.

| Required rejection | L-BFGS with gradients | COBYQA without gradients |
| ---: | ---: | ---: |
| 23 dB | 8 trials, 15.7 s | 139 trials, 86.3 s |
| 24 dB | 9 trials, 17.6 s | 157 trials, 97.4 s |
| 25 dB | 12 trials, 23.5 s | 206 trials, 126.9 s |

Both searches use the same starting geometry, 26 dimensionless variables, mesh, default solver, sample points and objective. A backward pass costs extra time per trial. Here it supplied the derivatives for all 26 variables at once and cut time to 25 dB by about 81%. We checked every derivative against a centered difference of ±0.00001 in its variable at the starting geometry.

To repeat the [benchmark](../examples/yagi_search.py), use Python 3.12 and install SciPy in the same environment. The antenna example itself needs only the regular Antsolve dependencies.

```sh
python -m pip install scipy==1.16.3
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python examples/yagi_search.py
```

The [individual runs](../examples/data/yagi_default.json) used Python 3.12.3, PyTorch 2.13.0, NumPy 2.5.5 and SciPy 1.16.3 on one performance core of an Intel Core Ultra 5 125H under Linux. We warmed both methods, alternated their order and took the median of five runs each. Peak resident memory of the process was 2.54 GiB. We kept the initial trust radius of 0.4 chosen for [earlier runs in compatibility mode](../examples/data/yagi_search.json). These numbers compare two searches on one model.

## How the optimizer works

1. **Keep the span fixed.** The reflector and last director stay 2,980 mm apart. Each length can change by up to 20 mm. Each interior position can move up to 36% of its smaller original neighbouring gap. Applying `tanh` to the variables keeps elements in order. All variables start at zero.
2. **Solve at 430, 435 and 440 MHz.** Use 19 segments per element, including nine on either side of the one-segment feed. Keep the same 266 requested segments throughout the search. Sample the forward direction and every 3° from 90° to 180°. Mirror symmetry supplies the other half.
3. **Penalize strong rear lobes, poor matching and low gain.** The objective takes a smooth maximum of rear gain relative to forward gain across all sampled frequencies and angles. It uses `0.6 × logsumexp(relative_dB / 0.6)`. Add 30 times the sum of squared shortfalls below 16.45 dBi realized gain and 25 times the sum of squared SWR excesses above 1.28. These are soft penalties.
4. **Continue beyond the timing target.** PyTorch’s L-BFGS used 44 iterations and 50 trials including the line search. We rounded all dimensions to the nearest millimetre and checked 41 frequencies with 322 requested segments. At each frequency the script samples forward and 181 rear directions from 90° to 270° in 1° steps. The [deck](../examples/yagi-default.nec) records all 361 azimuths from 0° through 360°. The worst SWR was 1.39:1 and the lowest realized gain was 16.28 dBi.

## Changing the mesh

Repeat the band check at 1 MHz intervals. The entries below are minimum front-to-rear ratios in dB. The source spans the same 12 mm on every mesh. Antsolve resolves the 28 free ends internally, adding 112 intervals on all four meshes.

| Requested per element | Antsolve original | Antsolve redesign | NEC2DX original | NEC2DX redesign |
| ---: | ---: | ---: | ---: | ---: |
| 15 | 19.73 | 28.96 | 19.51 | 28.24 |
| 19 | 19.73 | 28.96 | 19.15 | 26.75 |
| 23 | 19.73 | 28.96 | 18.93 | 25.79 |
| 27 | 19.73 | 28.96 | 18.77 | 25.12 |

Antsolve is less sensitive to the mesh here. NEC2DX's peak SWR on the redesign reaches 1.56:1 with 15 and 1.51:1 with 27 segments per element. A design that needs to meet a strict limit in both models should allow more margin.

## Cutting and drilling errors

We applied the same 32 sets of random errors to both cut lists. Each length and each interior position received an independent uniform error. NumPy’s `default_rng(20261218)` supplied 32 rows of 26 draws, lengths first, with the same draws scaled to each range. The end positions and feed gap stayed fixed. For each pair we computed the lowest front-to-rear ratio at 1 MHz intervals from 430 to 440 MHz in Fortran NEC2DX, then subtracted the original design’s minimum from the redesign’s minimum.

| Error range | Median advantage | Smallest advantage in the sample |
| ---: | ---: | ---: |
| ±0.5 mm | 6.52 dB | 3.20 dB |
| ±1.0 mm | 5.89 dB | 0.92 dB |

The worst SWR in the ±1 mm sample was 2.36:1 for the redesign. A particular build can fall outside the sample. Mounts and feed arrangements can shift the pattern too. The [research checkout](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/design/README.md#rear-rejection-on-a-14-element-yagi) includes the [individual checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/design/evidence/yagi-default.csv).

## Rear lobes on the range

The National Bureau of Standards [measured six Yagis at 400 MHz](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17).
From three to five elements, the measured forward gain rose 2.1 dB
and the front-to-back ratio rose **7 dB**. The three-element antenna
has two published lengths for its first director. With the 0.424λ
length from the table, Antsolve predicts 2.24 dB more forward gain
and **0.77 dB less** front-to-back rejection. Using 0.442λ from the
chart gives 1.55 dB more gain and **5.10 dB more** rejection.
[Which length was built](accuracy.md#the-biggest-remaining-limitations)
remains unknown. See the [gain and beamwidth measurements](antenna-validation.md#1-yagi-arrays-at-400-mhz)
for the NBS arrays.

The optimization above targets the strongest lobe anywhere in the rear
half of the horizontal cut. Our elements are vertical, so that cut is
perpendicular to them, the H plane. NBS mounted its elements horizontally.
The dashed vertical pattern in [Figures 14–19](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=22)
gives the corresponding cut.

![Approximate H-plane rear rejection was 8, 14, 14, 17, 19 and 19 dB in order of boom length. Antsolve predicted 15, 11, 15, 18, 18 and 18 dB.](figures/yagi-sector.svg)

On the four longest booms the largest difference was about 1.4 dB.
On the shortest it was nearly 7 dB. We can read those curves to
roughly half a dB. The plot uses the table length.
The [Fortran NEC-2 results](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/patterns/yagi.csv)
show a similar spread in the `rear_H_dB` column. The 29 dB figure
for the optimized design remains a prediction.
