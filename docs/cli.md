# Run NEC-2 decks from the command line

The installed command `antsolve` and `python -m antsolve` accept the same arguments. Supply the deck path or `-` for standard input. Reports go to standard output unless you give a new file name with `-o`. Include the file name even when writing to a subdirectory, for example `-o reports/antenna.out`. The directory must already exist.

## Use a model from an antenna editor

Export a complete NEC-2 deck with the editor's variables, formulas and
special instructions resolved. Keep the original segments to compare with
a previous calculation. Check the [supported cards and fields](cards.md)
and the following input rules.

* Start each card in column 1. Use printable ASCII throughout, including
  comments. Keep all content within 80 columns. Use spaces for padding,
  LF or CRLF line endings and no tabs or blank lines.
* Start each job with optional `CM` comments followed by a required `CE`.
  End geometry with `GE` and finish the program with `EN`.
* In free fields, spaces and commas in a row count as one separator.
  Write an explicit zero for a skipped interior value. On a numerical
  card, `!` starts a trailing comment.

Run the examples from the source directory and choose a fresh output
name for each run. The [published geometry](../examples/yagi-dk7zb.nec)
and [redesign](../examples/yagi-default.nec) from the
[14-element Yagi example](yagi.md) use free-field input.

```sh
antsolve examples/yagi-dk7zb.nec -o original.out
antsolve examples/yagi-default.nec -o redesign.out
```

You can read the output as text or use [Python to access the results](worked-examples.md#read-a-nec-2-report-and-its-numerical-results). A GUI that can import NEC-2 listings may also be able to display the report. The [compatibility tests](qualification.md) cover numerical programs such as the xnec2c examples. GUI import and solver-launch conventions are untested. Antsolve has no GUI plug-in.

## CPU threads

Antsolve leaves PyTorch’s thread settings alone. For small models, giving
one solve every available core can slow it down. Try one thread per process
when running several independent decks. For example, on Linux or macOS run

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 antsolve examples/yagi-default.nec -o yagi.out
```

For a single large model, try several thread counts on your machine. The
[solver timings](validation.md#what-it-costs) use a single CPU core.

## Compare two calculations

Run the same dipole with both methods. The third command splits each input segment in two before automatic end refinement. All three listings show the original 21 segments.

```sh
antsolve --compat examples/half.nec -o historical.out
antsolve examples/half.nec -o default.out
antsolve --subdivisions 2 examples/half.nec -o finer.out
```

With no solver flag, Antsolve integrates the wire field equation and places additional knots near ends and corners. The report heading reads “Antsolve, default solver”. Both `--solver default` and the earlier spelling `--solver galerkin` select this calculation.

Use `--compat` or `--solver nec2` for the historical method. To keep the original cuts, omit `--subdivisions` or set it to `1`.

Choose the reader separately. To run the same calculation as the first
command on the [fixed-column dipole](../examples/half-fixed.nec), use

```sh
antsolve --compat --dialect fixed-bz examples/half-fixed.nec -o fixed.out
```

A known model limitation can trigger an [accuracy warning](diagnostics.md#where-to-check-a-result) on standard error while the calculation completes. The warning stays out of the report. The default solver warns about an [unused frequency card](cards.md#frequency-sweeps) after the last calculation. In compatibility mode check the frequency printed in the listing. The runner preserves card order.

## Limit the size of a job

`--max-actions N` limits the number of scheduled actions across all jobs
in the file. A frequency sweep with 101 frequencies and 361 directions
of incidence can produce 36,461 actions from a single request. Each
observation of an existing solution and each `WG` save also counts.
The default is 1,000,000. Individual card limits still apply.

`--max-matrix-mib N` sets a limit in MiB on the largest main dense matrix
that Antsolve plans to allocate. For example, `--max-matrix-mib 512` allows
a 512 MiB matrix. The check accounts for internal cuts and block assembly.
Allow additional memory for temporary arrays, saved factors and results.
This option is unavailable with `--compat`.

## Read and write files

| Option | Effect |
| --- | --- |
| `--dialect free` | Read free fields and default to the `nec2d` report layout. This is the default input dialect. |
| `--dialect fixed-bz` | Read January 1981 fixed columns and default to the `nec1981` layout. |
| `--layout nec2d` or `--layout nec1981` | Override report formatting while keeping the input dialect and its file names. |
| `--ground-table PATH` | Supply a [matching double-precision SOMNEC file](somnec.md#table-lifetime) for `GN 2`. The solver can generate the table if omitted. |
| `--green-file PATH` | Read a saved system for `GF`. Use the original solver, dialect and subdivisions. |
| `--artifact-dir DIR` | Place side files in an existing directory. By default they go beside the report, or into the current directory for standard output. |

Use a separate directory for each run that writes side files. The free-field dialect can produce `fort.8` for geometry, `PLTDAT.NEC` for plots and `NGF2D.NEC` for `WG`. The fixed-column dialect uses `fort.20` for `WG`. The last `WG` supplies the final file.

## Reuse a saved system

Save a dipole at 299.8 MHz and drive it in a second process. Start with a fresh directory.

```sh
mkdir dipole-run
antsolve --subdivisions 2 - -o dipole-run/save.out <<'DECK'
CE Save a dipole
GW 1 7 0 0 -.25 0 0 .25 .001
GE
FR 0 1 0 0 299.8
WG
EN
DECK
antsolve --subdivisions 2 --green-file dipole-run/NGF2D.NEC - <<'DECK'
CE Drive the saved dipole
GF
GE
EX 0 1 4 0 1
XQ
EN
DECK
```

Within one deck, a job after `NX` can read the preceding save with `GF`. Only `--compat` on the original cuts writes [native NEC-2 factors](ngf.md). The default solver and refined NEC-2 use method-specific checkpoints. Keep the solver, subdivisions and input dialect the same at restart.

Antsolve can read checkpoints from before the rename when the numerical version matches. Rerun `WG` for Galerkin preview saves and version 4 saves of `GN 2` wire systems without an explicit `KH`.

## Exit status

The runner stages the report and side files before publication. It refuses existing destinations and needs hard links for file output. Standard output stays empty until the run completes and any side files are published. Diagnostics go to standard error.

On a name conflict or a failed write to standard output, the runner tries to remove the files it just published. It checks that each name still refers to its staged file before removing it. A reader may already have received part of the report when a pipe closes.

| Status | Meaning |
| --- | --- |
| `0` | Success |
| `1` | Invalid deck or saved file, numerical failure, or file error |
| `2` | Incorrect command usage |
| `3` | Unsupported card or combination, including incompatible cuts on a restart |
