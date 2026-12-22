# How to repeat the two York searches

Read the [protocol](protocol.md) before interpreting the
[results](README.md). The two searches use the same twelve specimens.
They answer different questions about the same measurement.

## Apparatus and measurement

[Mann, §2.5.1](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=94)
describes 6.35 mm diameter rods at the center of a 1.22 m square
aluminium sheet. A bulkhead BNC beneath the sheet connects its inner
conductor to the rod and its shield to the sheet. A network analyzer
was calibrated at the antenna base with open, short and matched loads.
Each sweep had 401 equally spaced samples starting at 10 MHz and
ending above resonance. A polynomial fit located the zero crossing
of reactance. [Table 2.3 and the following page](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
give the [readings](../york/table.csv) and a 1 mm cutting tolerance.
The [source manifest](../documents.csv) identifies the exact PDF.

Keep Mann's reporting convention. If a 1 V peak drive supplies a peak
current I, the reported impedance is 2/I in ohms. The factor of two
changes the displayed resistance and reactance but leaves a zero of X
unchanged. Power balance uses the actual monopole input power.

## Metal and excitation

* **Fortran NEC2DX and OpenNEC 2.5.1** use the same physical
  [connected square grids](../square/wire.md) and their original wire
  kernels. Each grid edge is one segment with radius equal to its
  length divided by 2π. A finer grid around the foot meets the
  vertical rod. A single wire segment at the base carries the source.
  Its length is only about 1.5 rod radii. The grid is an approximation
  of a continuous sheet and the source is very short for a thin-wire
  calculation.
* **Antsolve** uses the same [surface model and symmetry
  reduction](../square/method.md) as in the earlier comparison. An
  open conducting tube shares current with a conducting sheet around
  the full rim of the tube. Eight reflected copies of a sector enter
  the matrix and radiation calculations. The source is a uniform
  axial field over a band at the base, with the same physical width as
  the driven wire segment in the other two solvers.

Both models radiate into free space above and below the sheet.
Neither includes the BNC transition, the external cable or metal loss.
In all three solvers the source width is h/N, where N is the nearest
odd integer to 2h/(9.525 mm) at nominal height h. This reproduces the
driven extent of the [earlier image calculation](../expanded/rods.py).

## Frequency from height

[Create each antenna](predict.py) from the nominal height alone,
using 0.225 × 299800 / h MHz to size the mesh for h in mm. The
frequency scale uses 299.8 Mm/s, consistent with the earlier grids.
The models keep their own field constants. Use a coarse and a finer
mesh and keep each fixed throughout the sweep. The finer result is
always the scored prediction.

Search for the rising zero of input reactance in the quarter-wave
band. The [search](search.py) checks the sampled signs, interpolates
frequency as a quadratic function of reactance through the bracket
endpoints and one neighboring sample, then solves again at that
frequency. If the estimate would leave the bracket use a secant
step or bisect it. Keep a direct evaluation with |X| ≤ 0.005 Ω and an
opposite sign within 0.02% of the candidate. Check both sides if the
direct value is exactly zero. These are numerical stopping criteria.
The six decimal places in the traces identify the trial frequencies
and lengths, far beyond the physical resolution of the experiment.

The [scorer](check.py) replays the sweep and every refinement before
joining the predicted resonances to the measured frequencies. The
primary error for each specimen is 100 × (predicted/measured − 1).
The mesh change in percent is 100 × (fine − coarse)/fine. Flag
absolute changes above 0.25%. This comparison can detect a large
dependence on discretization. It gives no upper bound on the error
that remains on the finer mesh.

## Cut length from frequency

The [inverse calculation](cut.py) supplies the measured frequency
as the **target**. Start from the published nominal length and reuse
the corresponding [original impedance](../square/README.md) from
each solver on each mesh. Those meshes were sized at the target,
so their counts can differ from the forward searches. For example,
the 74 mm rod uses 1,567 independent currents on the finer sector in
the frequency search and 1,480 in the length search.

Freeze the return path, feed width, diameter and segment counts.
Change the upper endpoint of the wire rod. For the surface tube, keep
its first and last two feed widths intact and stretch only the region
between them. Bracket each cut from the nominal length with an 8% step
in the direction indicated by the initial reactance. Use the same root
and direct verification rules as for frequency. The numerical bracket
applies to length here.

The signed error is the model's proposed cut minus the nominal cut in
mm. The signed change on refinement is the finer cut minus the coarse
cut. Flag absolute changes above 1 mm. Report errors even inside the
1 mm cut tolerance. The exact as-built lengths are unknown. The
experiment does not measure a physically adjusted second antenna.

### How the cutting tolerance affects the comparison

As a sensitivity check after specifying the scores, allow each
as-built rod to differ from its nominal length by any offset δ
between −1 and +1 mm. Keep both predictions and the measured target
fixed. For proposed cuts that exceed the nominal length by signed
amounts m (Antsolve) and w (wire grid), the difference in absolute
errors for that rod is

$$
|m-δ|-|w-δ|.
$$

Both models must have the **same** δ on the same rod. This expression
is constant outside the interval between m and w and monotone within
it. Evaluate both endpoints −1 and +1, keep the smaller and larger
differences on each rod, then average the twelve minima and the
twelve maxima. These are bounds on the paired mean difference if
each rod can have its own offset. No probability distribution or
confidence level is assumed. This check varies the reference lengths
only. It leaves uncertainty in the measured frequency and feed
dimensions unquantified.

## Checks and files

The [frequency](frequency.csv) and [length](length.csv) traces retain
every direct observation. Level 1 is coarse and level 2 is the finer
mesh. `size` counts all wire segments or independent current
coefficients in one Antsolve symmetry sector. For wire grids,
`power_ratio` is radiated power integrated over solid angle divided by
input power. `coarse_power_ratio` uses half as many angular intervals
in each coordinate on the **same** current solution. For Antsolve, the
[surface checks](../square/method.md#energy-and-reciprocity) include
a relative linear residual, a transmit/receive reciprocity discrepancy
and an independent integral over both hemispheres. The archived
starting points for length use the maximum discrepancies over three
drive widths. New calculations use only the original drive.

The [frequency comparison](comparison.csv) and
[cut comparison](cuts.csv) retain one row per specimen and solver.
`image_R_ohm` and `image_X_ohm` are the doubled values at the directly
tested root on the finer mesh. `status` and `coarse_status` describe
the root searches. A status of `ok` means the direct crossing
criteria were satisfied. `mesh_flag` and `power_flag` report separate
checks. The latter is 1 when `power_defect`, the absolute value of
the power ratio minus one, exceeds 0.01. The scores include such
cases without any adjustment for the discrepancy.

## Reproduce from a checkout

Standard Python 3.10 or newer can replay the saved searches, audit the
mesh counts, and verify the two comparisons. The controls in
`test_cut` additionally use the same research dependencies as a
surface calculation.

~~~sh
p=research.validation.resonance
python -S -m "$p.check"
python -S -m unittest "$p.test_search" "$p.test_check"
~~~

For direct calculations use a C++17 compiler, NumPy, PyTorch and
SciPy. Follow the [historical build instructions](../expanded/replay.md#executables)
to set `ref` and `onec`. The wire calculations run the two pinned
executables directly. Only the 3,000-segment case uses a
[longer wall timeout](native.py), 480 s to allow for thermal pauses.
The 120 s limit on smaller cases and all compatibility replay limits
are unchanged. Keep one numerical thread per process.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest "$p.test_cut"
python -m "$p.predict" "$out/default.csv"
python -S -m "$p.predict" "$out/native.csv" --native "$ref" "$onec"
python -m "$p.cut" "$out/cut-default.csv"
python -S -m "$p.cut" "$out/cut-native.csv" --native "$ref" "$onec"
python -S -m "$p.check" --frequency "$out/default.csv" "$out/native.csv" \
    --length "$out/cut-default.csv" "$out/cut-native.csv"
~~~

To check one mesh before committing to a full study, add
`--height 295 --level 1` and choose a different output file.
A repeated solver command appends only missing evaluations if the
existing file matches the prescribed search prefix. Use a fresh
directory after changing the model, executable or settings. Add
`--export "$out/results"` to the final scorer to save combined
traces and tables separately.
