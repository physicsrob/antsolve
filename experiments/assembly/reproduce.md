# Reproducing the assembly calculations

Use a full source checkout. The [backend package](../../docs/release.md)
contains the solver. The numerical records and independent methods
live in this repository. All commands below start at its root.

## Review the saved evidence

With Python 3.10 or newer and Make, the following runs the comparison
code, including the negative controls. It uses no numerical libraries
and does no electromagnetic solves.

```sh
make check-assembly-evidence PY="$(command -v python)"
python -B -S -m experiments.assembly.check --verbose
```

The second command shows the individual reports. For one result, use
`python -B -S -m experiments.assembly.check_narrow` or replace
`check_narrow` with `check_pairs`, `check_site` or `check_blocks`.
The checks read [candidate records](predictions/), [conductor
references](wirecheck/README.md) and [material references](volume/README.md).
The original and reserved comparison rules are in [the protocol](protocol.md).
The tests fail when, for example, dropping interference produces
impossible radiated power or the right total heat is assigned to the
wrong objects.

## Solve a selected fixture

For a first calculation use the [public examples](../../docs/assemblies.md).
For the numerical studies below use PyTorch, NumPy and a C++17 compiler,
with the checkout as the working directory. Use one thread per process.
Keep generated files separate from the recorded predictions.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=.build/assembly-reproduction
mkdir -p "$out"
python -m experiments.assembly.pairs control fine "$out/control-fine.csv"
python -m experiments.assembly.site pec fine "$out/site-pec-fine.csv"
python -m experiments.assembly.narrow "$out/crossing-fine.csv" --check fine --gap-mm 4.44
python -m experiments.assembly.blocks nominal fine "$out/nominal-fine.csv" --extra
```

Each line after setup is independent. The scripts write SI units,
`_re` and `_im` for each complex component, and peak phasors.
Fields P and Q use the [same global direction and polarization
frame](wirecheck/protocol.md#fixed-scales-and-decisions).
The doublet fields are scaled to 1 W accepted. The pair and two-block
fields retain the specified peak voltages. The support fraction R and
the power imbalance are **fractions**, with no factor of 100.
The impedance slopes are in Ω/m. Material slopes hold loss fixed.

The large models use dense matrices on the CPU. The final circular
two-block model has 6,541 unknowns. One full complex128 matrix occupies
about 653 MiB. Allow room for several copies and the solver workspaces.
The study scripts use a higher memory ceiling than the public default
for the largest controls. A ceiling is a preflight estimate. Other
objects held in the Python process also consume memory.

For repeated configurations, append `--cache "$out/operators"` to
any of these four scripts. The [optional study cache](records.py)
stores raw integral arrays by input and implementation. Use a private
directory and an unchanged toolchain. The complete series can use
more than 10 GiB on disk. The solver, material correction, drive,
field measurements and gradients are recomputed. There is no disk
cache of numerical operators in the library.

## Change one input at a time

* [Short wires](pairs.py) take cases `control`, `reserved` or `copper`
  and grids `fine`, `axial`, `angular` or `quadrature`. The reserved
  output files start with `reservedpair-`. The fine calculation adds
  a JSON file with the polarization, heating and feed-work matrices.
* [Ladder line](site.py) takes `pec` or `copper`. Start with `survey`.
  Check `fine` against `wire_axial`, `wire_finer`, `wire_angular`,
  `support_axial`, `support_angular`, `support_modes` and `quadrature`.
  The bare and loaded files use the same doublet. For the additional
  exterior-field probe use `pec fine "$out/site-pec-fine-exterior.csv" --trace-only`.
* [Smaller gaps](narrow.py) use the [separate search rules](narrow.md).
  Keep the initial survey, its higher angular order and the proposed
  gap distinct. Test the proposal unchanged. The `fine` perfect-metal
  file includes the two adjacent points. The `--copper` calculation
  holds the same position and takes its own unsupported baseline.
* [Dielectrics](blocks.py) use `nominal` or `reserved`. Run `fine --extra`
  with the output path before the flag, plus `solid`, `axial`, `metal`
  and `quadrature`. Use `--flux 24` on `fine` for the exterior check.
  For the offset case also use `--flux 32`, compare `solid7` and `solid8`
  and repeat the other controls with the `refined_` prefix. Run
  `solid8` with `--reverse` to reverse material order and integrate
  each box again. A smaller `nominal smoke` calculation with `--check`
  compares the reciprocal derivative calculation against forward AD.

For example, to reproduce just the search and its acceptance points
in a shell, after the setup above, run

```sh
python -m experiments.assembly.narrow "$out/site-pec-narrow.csv"
python -m experiments.assembly.narrow "$out/site-pec-narrow4.csv" --modes 4
python -m experiments.assembly.narrow "$out/site-pec-search.csv" --search
for grid in fine wire_axial wire_angular support_axial support_angular quadrature
do
  python -m experiments.assembly.narrow "$out/crossing-$grid.csv" \
    --check "$grid" --gap-mm 4.44 --cache "$out/operators"
done
```

Use `--cuts --gap-mm 4.44` in place of `--check fine --gap-mm 4.44`
to sample the principal planes. The [figure generator](figure.py)
uses the three stored perfect-metal results.

## Which check answers which question?

`make test-joint` exercises the live implementation, including
reciprocity, differentiation, power, geometry and memory. The
[isolated package check](../../tests/joint/check_installed.py) with
`--assemblies` runs the public Python examples from the wheel and
compares the gradients obtained by reverse AD with saved forward
derivatives. The [independent studies](README.md#study-guide) give
their own reproduction instructions, including optional research
dependencies. The full NEC-2 deck check is [separate](../../docs/release.md#check-numerical-behavior).
