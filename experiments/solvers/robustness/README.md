# Where can Antsolve give a convincing wrong answer?

Review of `0.1.0rc2` at `9045fa6`, 20 December 2026 UTC. The first three
findings reproduced on both the [checkout](evidence/measurements.json)
with Python 3.12 and PyTorch 2.13 and the [installed wheel](evidence/minimum.json)
with Python 3.10 and PyTorch 2.6. Both used double precision on CPU.

[Follow-up on the five findings](follow-up.md) ·
[Sommerfeld derivative check](soil-gradients.md)

The measurements and recommendations below describe RC2. The follow-up
records which results changed and which limitations remain.

**Keep the current solver as the default. Fix the cases that let an invalid result
pass as a good design.** The first two changes can preserve NEC-2 input,
connectivity, segment numbers and historical output. The third needs a
decision about the ground calculation before changing its derivatives.

| Order | Failure | First change | Evidence that would close it |
| --- | --- | --- | --- |
| 1 | Segment counts can change connectivity or hide a duplicate wire | Check the resolved spans before adding internal cuts | Reject duplicate metal across different cuts. Identify unresolved taps without changing the circuit. |
| 2 | A stable mesh predicts 181% of the input power escaping into the air | Test a one-sided power bound over passive ground | Detect the excess with two angular resolutions. Report negative input separately. Keep valid lossy cases quiet. |
| 3 | An optimizer can follow a different slope when the same wire is described backwards | Expose the ambiguous Sommerfeld branch | At a smooth point, both wire orders and both sides of the derivative agree. Otherwise tell the caller the slope is undefined. |
| 4 | Small inputs can demand very large allocations | Calculate the expanded work before committing memory | Give a useful estimate or a controlled error before constructing the large arrays or action list. |

## 1. Validate the circuit before solving it

Put a 22 cm branch at `x = 0.13 m` on the right arm of a 50 cm dipole at
300 MHz. Hold the 20 mm driven span, left arm, branch, radius and source
fixed. Only the segment count on the right arm changes.

| Cuts on right arm | Resolved ends at the tap | Antsolve input impedance, Ω | Fortran NEC2DX, Ω |
| --- | ---: | ---: | ---: |
| 9 | 1 | 86.57 + j65.83 | 83.76 + j56.64 |
| 10 | 3 | 112.72 + j256.49 | 110.92 + j254.33 |
| 39 | 1 | 86.88 + j70.22 | 90.05 + j64.80 |
| 40 | 3 | 112.74 + j256.51 | 119.15 + j266.07 |
| Explicit joint, 5 + 5 | 3 | 112.72 + j256.49 | 110.92 + j254.33 |

The deck gives no warning. [GE](../../../antsolve/topology.py#L129) reconciles
existing segment ends. Odd counts leave the branch electrically open.
Both answers follow the historical convention. With the Python API,
[physical contact validation](../../../antsolve/design/physical.py#L184)
rejects the undeclared tap. Sharing a `Point` reproduces the [connected
deck](evidence/straight.csv) to within `3e-12` Ω.

**A duplicate wire can escape validation.** Enter the same 50 cm wire
twice. Antsolve rejects 11 + 11 segments. At 11 + 12 it gives only a
close-wire warning and returns **111 million A** peak segment current
for a 1 V source. The [existing check](../../../antsolve/solvers/kernels.py#L47)
depends on two generated boundaries coinciding. The
[test for reversed wires](../../../tests/test_solver_accuracy.py#L37)
uses equal cuts.

The [matrix measurements](evidence/internal.json) explain why a successful
solve is a weak safeguard. The 2-norm condition number rose from 263 to
`4.52e14`. The residual divided by the right-hand-side norm was `5.14e-4`,
yet dividing by `‖A‖F ‖x‖ + ‖b‖` gave `2.97e-17`. The [response
checks](../../../antsolve/solvers/problem.py#L321) accept finite currents of
the expected shape. A perpendicular crossing missed by both sets of nodes
even had a condition number near 263.

**Recommendation.** In Antsolve, after GE and before refinement, detect
coincident conductor intervals in either direction, including partial
overlap. For a tap or crossing with no shared node, report both resolved
span IDs, the location and how to specify a joint. Never weld the wires
automatically. Keep compatibility mode unchanged. Reserve conditioning
estimates for an additional diagnostic.

**How often might this matter?** The [geometry screen](public_geometry.py)
examined the first resolved geometry of 192 public programs. It found
two exact duplicate cases that Antsolve already rejects. Nine other programs
had spans within the sum of their radii without a common endpoint. Two
of the nine had axes within `1e-11` m. In `xnec2c-1563d467e1911612`,
span 58 ends at (1.4, 0, 0.79) m inside span 12. The earlier
[public replay](../default/evidence/programs.csv) recorded a warning and a
sphere power discrepancy of just `4e-6` on that program. Power alone
cannot establish intended connectivity.

These are [candidates for inspection](evidence/public-geometry.csv).
Some close spans are joined through a short third conductor. In
`catalog-106c36a76dbbcb2b`, span 3 bridges spans 2 and 4. Rejecting every
clearance hit would be too aggressive. The screen skips pairs sharing a
single endpoint and records the closest pair per flagged program.

## 2. Check power even when the mesh looks stable

A [10.2 m horizontal dipole](low-dipole.nec) at 14.2 MHz has a 1 mm
radius, a 20 mm driven span and a height of 0.70 m. Set εr = 80 and
σ = 4 S/m. For a lossless wire over passive earth, the air can receive
at most the accepted power. Integrate the actual field over the upper
hemisphere.

```text
P_air = ∫ (|rEθ|² + |rEφ|²) / (2η) dΩ
0 ≤ P_air ≤ P_accepted − P_wire_loss − P_network_loss
```

[Solution.radiated](../../../antsolve/results.py#L75) calculates the
right-hand budget by subtraction. The CLI prints 4.825 mW for both
`INPUT POWER` and `RADIATED POWER` without a warning. Look at `AVERAGE POWER
GAIN` in the same report. Its linear value of 3.62392, averaged over 2π
steradians, gives an upward fraction of `3.62392 × 2π / 4π = 1.81196`.

```sh
python -m antsolve experiments/solvers/robustness/low-dipole.nec
```

The existing [power balance](../../../antsolve/design/diagnostics.py#L86)
correctly limits its equality test to free space and perfect ground.
Finite soil can absorb the difference.

| Antsolve ground model | Requested segments | Input, mW | Upward, mW | Upward / input |
| --- | ---: | ---: | ---: | ---: |
| Reflection, default | 21 | 4.825 | 8.742 | 181.19% |
| Reflection, same feed width | 161 | 4.806 | 8.802 | 183.13% |
| Sommerfeld | 21 | 12.868 | 4.930 | 38.31% |
| Perfect conductor | 21 | 3.307 | 3.307 | 100.00% |

[Mesh selection](../../../antsolve/design/selection.py#L197) met a 1%
target on the 21-segment model. The largest change in impedance or
gain at the two chosen directions was 0.81%. Doubling angular resolution
from 24 × 48 to 48 × 96 changed upward power by `4.52e-11` W. A uniform
deck `RP` grid gave 181.20%. At 0.60 m the reflection model gave **−0.636 Ω**
resistance. A second soil, εr = 20 and σ = 0.03 S/m, at 0.45 m gave
143.47% after meeting the same 1% target on 84 segments. No accuracy
warning appeared in these tests.

The failure survives a conventional single `GW` with 21 equal cuts.
[Fortran NEC2DX and Antsolve](evidence/straight.csv) gave 181.21% and
181.36% respectively. This implicates the shared [reflection
approximation](../../../antsolve/solvers/integrals/soil.py#L47).
For low wires, compare `ground_model="sommerfeld"` or `GN 2` at a fixed
frequency. Passing the bound establishes only one necessary condition.

The [public comparison](evidence/public-soil.csv) covered all 231 distinct
drives in the 41 finite-soil programs selected by their first action,
202 with `GN 0` and 29 with `GN 2`. The largest refined fraction was 89.06%.
The largest angular refinement change was 0.218 percentage points.
[The probe](public_soil.py) preserves screens and requested cliff modes.
Three drives needed an added `RP 0` projection. These frequencies share
models, so the counts cannot estimate a failure rate.

**Recommendation.** Add a separate passive-ground check that reports
signed watts, available power, upward power and quadrature change. Flag
an excess only when it clearly exceeds integration uncertainty. Handle
a nonpositive denominator explicitly. Start with passive voltage-driven
wires over homogeneous soil. Keep the selected ground model visible and
honor explicit deck choices. Give mesh stability and physical validity
separate results.

## 3. A geometry derivative depends on wire order

Place a straight 50 cm dipole 5 cm over soil (εr = 13, σ = 0.005 S/m)
at 300 MHz with Sommerfeld ground. Differentiate impedance with respect to
sideways motion of the right tip. Use ten fixed cuts per arm, hold the
voltage direction fixed and reverse only the two passive wire descriptions.

| Measurement | Forward arm order | Reversed arm order |
| --- | ---: | ---: |
| Impedance, Ω | 76.7891 + j50.5756 | 76.7891 + j50.5756 |
| Derivative, Ω/m | +0.3371 + j0.1394 | −0.3039 − j0.0760 |

The impedance changed by `3.04e-13` Ω. The slope discrepancy persists at
five and fifteen cuts per arm. Moving the tip left or right by 1 µm
gives identical impedances. A centered difference is zero, while the
[one-sided slopes](evidence/gradients.json) approach opposite nonzero
values as the step shrinks. This is evidence of a kink. Setting the
gradient to zero would conceal the ambiguity.

The [ground assembly](../../../antsolve/solvers/integrals/assembly.py#L133)
can sample a [Sommerfeld table correction](../../../antsolve/solvers/integrals/soil.py#L79).
This correction uses a [radius displacement](../../../antsolve/kernels/ground.py#L160)
whose sign depends on the vertical component of a cross product.
[Reversing just this displacement](gradients.py) in a temporary test
flipped the slope exactly while preserving the impedance. At 30 cm
height the slope was effectively zero in both orientations.

A separate two-element control varied length, height, radius, element
position and tilt, frequency where supported, and observation direction.
Across free space, perfect ground, reflection and Sommerfeld, the largest
`|autograd − reference| / (1 + |reference|)` was `1.92e-6` for centered
differences and `4.19e-11` for PyTorch `jacfwd` and `jacrev`. The outputs
were resistance, reactance, two field components and gain.

**Recommendation.** Test reversal and both one-sided slopes at branch
boundaries. Flag a direction where no unique derivative exists. Evaluate
a symmetric treatment against an independent field reference before
changing the forward calculation. Until then, perturb a symmetric starting
geometry in both directions and verify the actual objective decreases.

## 4. Make large jobs predictable

* [Requested intervals](../../../antsolve/solvers/problem.py#L204) are
  limited before [corner and end refinement](../../../antsolve/solvers/ends.py#L16).
  A 512-leg right-angle zigzag becomes 5,120 internal intervals. With
  finite soil the [blocked path](../../../antsolve/solvers/integrals/blocked.py#L21)
  is ineligible. One [dense 3n × 3n complex128 array](../../../antsolve/solvers/integrals/pairs.py#L184)
  alone needs 3.52 GiB. This is a size calculation. The probe stops before
  assembly. Report internal counts and the selected assembly method, then
  check an optional memory budget. Preserve [legitimate large blocked
  solves](../default/README.md#large-wire-grids).
* **Correction to the original survey.** RC2 [already limits](../../../antsolve/program.py)
  the product of frequency and incidence counts to 100,000 per trigger.
  Repeated triggers and `NX` jobs can still accumulate many more actions.
  `parse_program` retains every action before `execute` can stream any results.
  An 86-byte example with 101 frequencies and 361 directions created 36,461
  actions and retained 12.3 MiB of traced Python allocations. Apply an
  aggregate limit across jobs while preserving validation order.

[Size probe](internals.py) · [Measurements](evidence/internal.json)

## Smaller changes worth making

| Weak point | Reproduction and remedy |
| --- | --- |
| [Replay instructions](../../../docs/design.md#keep-the-cuts-fixed-while-changing-dimensions) | The snapshot recipe omits `ground_model=s.ground_model`. Replaying the low Sommerfeld case by the listed fields alone changed impedance by 28.54%. Supplying the model reproduced the original exactly. Include the keyword and correct the introductory suggestion that Sommerfeld requires a deck. |
| [Parallel-wire warning](../../../antsolve/solvers/accuracy.py#L31) | Two 50 cm wires of 1 mm radius, 4 mm apart, warn. Moving one far end by 0.8 µm silences the warning. Test separation over the facing length as well as alignment. Exclude ordinary joints. |
| [Corner classification](../../../antsolve/kernels/domain.py#L18) | Translating a 45° inverted V by 1 m changed which corners received additional cuts. Impedance moved by 0.00288 Ω on rebuilt meshes and less than `1.1e-11` Ω on fixed cuts. Use a consistent tie rule. This is low priority. |
| [Release checklist](../../../docs/release.md#check-numerical-behavior) | Add [`make test-galerkin`](../../../Makefile#L177) and require the separate scientific reference tests to run. [RC2 ran them](../../../compatibility/acceptance/evidence/rc2/README.md). Following the shorter published checklist alone could miss those tests next time. |

## One complicated area I would leave alone

[Card grouping and restart stages](../../../antsolve/program.py#L516)
interact with [matrix and drive reuse](../../../antsolve/backend.py#L211).
A new input affecting the operator or source must be reflected in both
places. Keep the independent reuse checks when changing this code.

A [seeded sequence test](sequences.py) made 32,000 draws on one five-segment
dipole. The parser accepted 17,911 and returned a deck error for 14,089.
Of the first 950 draws, 515 distinct accepted sequences ran through both
methods, including lazy reports and file generation. Each method executed
1,346 actions. All 375 results that reused a setup matched fresh solves
[for that same method](evidence/reuse.json). This tests internal consistency.
The separate [ten straight-wire controls](reference.py) compared
impedance and, where requested, upward fraction with Fortran NEC2DX.
All ten compatibility runs agreed within the `1e-5` relative tolerance
used for the rounded reference numbers.

## Reproduce

From a source checkout with CPU PyTorch and NumPy, run the small examples
first. The [measurement script](check.py) also runs directly against an
installed wheel with the adjacent `low-dipole.nec` file. Use `--check` to
return status 1 on an unmet property. The probes deliberately expose open
issues and are outside the passing release suite. Preserve the controls
when promoting individual checks to regression tests.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m experiments.solvers.robustness.check --case tap --case geometry
python -m experiments.solvers.robustness.check
python -m experiments.solvers.robustness.internals
python -m experiments.solvers.robustness.gradients
python -m experiments.solvers.robustness.sequences
```

The integration checks ran separately with `make test-galerkin`. The
PyTorch interpreter ran 115 tests with seven skips. The scientific
interpreter passed all 12 reference tests, including the seven skipped
above. This survey changes no runtime or packaged files.

The optional commands below use the [local reference build](../../../compatibility/fortran/README.md)
and [public model cache](../default/README.md#public-models). Set `COMPAT_CACHE`
to the workspace `.build` directory. The CSVs contain derived measurements
and case IDs. The external models and binaries stay in the cache.

```sh
python -m experiments.solvers.robustness.reference --build "$COMPAT_CACHE/reference"
python -m experiments.solvers.robustness.public_geometry --cache "$COMPAT_CACHE"
python -m experiments.solvers.robustness.public_soil --cache "$COMPAT_CACHE" --jobs 4
```

[Checkout measurements](evidence/measurements.json) ·
[Minimum-version wheel](evidence/minimum.json) ·
[Antsolve validation](../default/README.md) ·
[Compatibility evidence](../../../compatibility/acceptance/evidence/rc2/README.md)
