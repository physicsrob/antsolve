# Plot output in the NEC2DX profile

The NEC2DX free-field reader supports PL. The January 1981 fixed-column grammar has no PL card. Choose the dialect for the input program. Re-rendering a listing in another layout leaves the file effects unchanged.

## Unit 8

A PL control opens `PLTDAT.NEC` and replaces the four plot selectors. It leaves the current set of sources, loads and observation requests active. Rows are appended in the order their corresponding measurements appear in the listing. Some supported requests produce **an empty file**. A zero-length file and an absent file have different meanings.

At GE, a nonzero second integer requests a wire geometry dump. Each row holds seven double-precision numbers and three integers. They are the segment center in metres, length in metres, elevation and azimuth in degrees, radius in metres, previous connection, absolute segment ID and next connection. Before the first PL, geometry records go to `fort.8`. After a PL they go to `PLTDAT.NEC`. The NEC2DX source resets the selectors after reading geometry. Thus PL 1 active at NX also requests the following job's segment geometry, even when that job uses bare GE. After that GE the following job needs its own PL to plot another solution.

These rules follow the [NEC2DX build](../compatibility/fortran/README.md) at MAIN lines 159–185 and 427–433, DATAGN lines 2679–2720, the current loops at lines 755–832, NFPAT lines 6551–6569 and RDPAT lines 7327–7352. The [earlier plot controls](../compatibility/contracts/native.md#plot-and-other-text-files) also document where other NEC ports differ. A failed NEW open on a pre-existing file is a host-specific case excluded from this profile. Use a fresh output directory.

## Selector meanings

| PL request | Rows |
| --- | --- |
| `1 1` or `1 2` | One record per printed wire current after PT selection. The first option gives complex current in A, the second gives magnitude and phase in degrees. PT 2 receiving summaries do not supply ordinary current rows. |
| `1 i j` | After any wire rows, `j` = 1, 2, 3 gives complex X, Y or Z surface current density in A/m. A value of 4 gives all three. With `i` = 0 only patch rows are requested. |
| `2 i j k` | Cartesian NE or NH data. Coordinate `k` = 1, 2, 3 selects X, Y, Z in m. Zero selects X. Field component `j` = 1, 2, 3 selects X, Y, Z and 4 gives all three. `i` = 1 gives complex fields, 2 gives magnitude and phase in degrees. E uses V/m and H uses A/m. |
| `3 i j k` | Ordinary RP. `i` = 1 or 2 selects the angle θ or φ in degrees. `j` = 1 or 2 writes that angle, the corresponding θ or φ field magnitude and phase in degrees. The range factor follows the listing. `k` = 1, 2 or 3 writes the angle and first, second or total gain in dB. |
| `3 1 0 3` | Each printed ordinary RP sample contributes a θ and total gain pair. The [four FUNET arrays](../compatibility/models/README.md) use this option. |

Setting both field and gain selectors in PL 3 writes two consecutive rows per direction with the field first. Gain selection uses the ordinary RP row, including power versus directive and the selected polarization basis. The optional normalized table does not replace that row. The RP 1 ground-wave branch bypasses these writes entirely. Examples of valid empty outputs include PL 2 2 5 1, PL 3 1 0 4, PL 4 and PL 5. Some other NEC ports assign these selectors different meanings.

## File checks

The [acceptance comparison](../compatibility/acceptance/criteria.md) requires the listing and side files from one run. The file reader is independent of the backend parser, kernels and writer. It checks the native GNU list-directed representation, including ASCII text, line endings, row count and order, field widths, precision, signs, finite values and complex punctuation. Each scalar double occupies 26 columns, each complex value 54 and each integer 12. File records retain the computed precision of the solve. The coordinates, field components and gains must agree with their own listing within its print precision.

When comparing the unrounded side files, require identical signed connection IDs. Use 10⁻¹⁰ relative plus 10⁻¹² absolute for coordinates and geometric quantities. Compare complex wire and patch currents at 10⁻⁵ relative and complex near and far fields at 10⁻⁴ relative, with the usual absolute floors and one-millionth table floor. Apply 0.01 dB to gain samples within 60 dB of the reference total peak in either run. Keep the ordinary complex field checks at every sample. No extra printed-precision allowance applies to the numerical file comparison.

## Native checks

The [four public references](../compatibility/contracts/plots.tsv) contribute 1,808 rows. The [plot reader](../compatibility/plot_reports.py) verifies the hash of each file, the exact input bytes, a clean native exit and the matching untimed listing. Candidate and reference files need separate numerical comparisons because the two solvers differ at some low-order digits.

| NEC2DX deck | Rows | Resolved gains | Largest resolved difference in dB |
| --- | ---: | ---: | ---: |
| [Auerbach](../compatibility/models/free/funet-auerbach.nec) | 722 | 720 | 2.36 × 10⁻¹² |
| [RA10](../compatibility/models/free/funet-ra10.nec) | 362 | 361 | 7.32 × 10⁻¹³ |
| [RA20](../compatibility/models/free/funet-ra20.nec) | 362 | 358 | 1.28 × 10⁻¹¹ |
| [RA20×4](../compatibility/models/free/funet-ra20x4.nec) | 362 | 337 | 1.39 × 10⁻¹¹ |

The largest absolute difference across all rows, including the 32 below the resolution cutoff, was less than 1.33 × 10⁻¹⁰ dB. [An additional 68 controls](../tests/test_plot_reference.py) cover PL changes, current selection, complex patch currents, all three field axes, near electric and magnetic grids, ranged far fields, directive gain, sweeps, empty output files and geometry output across NX. The controls reproduced all 554 PLTDAT rows, 21 fort.8 rows and eight zero-length plot files under these checks.

### Empty grids and average-only patterns

[Seven dipole controls](../tests/test_listing_controls.py) isolate the effect of omitting ordinary field rows. Each uses a seven-segment centre-fed wire in free space. The pinned NEC2DX executable created `PLTDAT.NEC` in all seven runs. The independent reader verified the listing and the plot file together for each run.

| PL card | Observation card | Plot rows | Bytes |
| --- | --- | ---: | ---: |
| `PL 2 2 4 1` | `NE` | 0 | 0 |
| `PL 2 2 4 1` | `NH 1 2 0 2` | 0 | 0 |
| `PL 2 2 4 1` | `NE 0 1 1 1 .1 0 0` | 1 | 183 |
| `PL 3 1 0 3` | `RP 0 3 2 2 0 0 45 90` | 0 | 0 |
| `PL 3 1 1 3` | `RP 0 3 2 1502 0 0 45 90` | 0 | 0 |
| `PL 3 1 0 3` | `RP 0 3 1 2 0 0 45 90` | 3 | 159 |
| `PL 3 1 0 3` | `RP 0 3 2 1 0 0 45 90` | 6 | 318 |

A zero near-field count leaves the field heading in the listing. For a two-dimensional RP grid, averaging digit 2 retains the average and suppresses ordinary angular rows. Option 1502 also prints six normalized gains while leaving the plot file empty. A single φ cut disables averaging, so all three ordinary samples reach the file.

### Reproduce the checks

Run the offline checks in a checkout with Python, NumPy and PyTorch installed.

```sh
python -m unittest tests.test_plots tests.test_plot_reports tests.test_plot_reference tests.test_listing_controls
```

To rerun only the seven dipole controls against the verified NEC2DX executable at `.build/reference/nec2dx`, use the optional native test. It checks both the executable digest and the deck set before launching a separate process in a fresh temporary directory for each case.

```sh
ANTSOLVE_PLOT_BUILD=.build/reference python -m unittest tests.test_listing_controls.ListingControls.test_native_plot_controls
```

The larger check also needs the historical [replay directory](../compatibility/reproduce.md). It reads the archived FUNET results and runs the 68 small, pinned controls in isolated directories. Use a fresh output name.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m tests.test_plot_reference --build .build/reference \
  --study .build/recovered-run > .build/plot-checks.tsv
```

The output includes hashes of the input, reference listing, reference files and computed files. Compare the companion NEC-2 reports separately using the [development scorecard](../compatibility/acceptance/README.md).
