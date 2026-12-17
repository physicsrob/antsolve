# Reference files, options and failures

[probes.py](probes.py) generates **100 small inputs** for [three archived builds](../fortran/README.md). Each recipe has at most one execution trigger. Some only inspect geometry, generate a file or provoke a specific failure. Every run uses a new process and working directory. The probes exercise reference behavior independently of any candidate computation.

[probes.tsv](probes.tsv) records 300 solver runs. Here `complete` means exit 0, EN echo, final run-time record and no detected nonfinite token in the listing. It can still mean a solver supplied EN at EOF, omitted requested data or produced an empty file.

| Build | Complete | Exit 0 before completion | Nonzero process exit | Reached trailer with nonfinite values |
| --- | ---: | ---: | ---: | ---: |
| NEC2DX | 70 | 28 | 2 | 0 |
| NEC2D | 70 | 28 | 2 | 0 |
| Sun-4 NEC-81 | 67 | 27 | 4 | 2 |

These counts include deliberate failures. [probe_inputs.tsv](probe_inputs.tsv) separately records the free parser's decisions on the same recipes. It accepted 8, declined 82 as unsupported and rejected 10 as invalid. These inputs were chosen to expose gaps. In particular, a geometry-only job ending in EN works on all three references and is rejected by the candidate.

## Examples that discriminate between implementations

| Cases | Observed result |
| --- | --- |
| `no_en`, `no_action` | Both free-field programs echo EN and print a trailer even when EN is absent. Sun-4 gets EOF with status 2. All three finish GE followed by EN without producing feeds. |
| `arc`, `loop`, `bad_arc` | A 180° GA works everywhere. A 360° loop gives 123.734 − j93.3283 Ω in both doubles. Sun-4 prints diagnostic 5 on stdout and exits 0. Its strict comparison uses a literal rounding to 360 in this build. All reject 420°. |
| `copy_all`, `copy_one`, `copy_pair` | Three wires of seven segments appear in tag order 1, 3, 2. One GM copy with F7 equal to 0, 1 or 1.002 gives 42 segments each time in the doubles. Sun-4 gives 42, 28 and 35 respectively. |
| `taper`, `missing_gc` | A zero GW radius and a GC length ratio of 1.1, with radii 0.5 to 1.5 mm, give 90.2653 + j46.857 Ω in NEC2DX. Omit GC and all three stop with diagnostic 19. |
| `overlap`, `sum` | 10 Ω and 5 Ω applied separately to segment 4 produce diagnostic 28, then the same printed feed as a single 15 Ω load in each program. |
| `ground2` through `ground6`, `cliff_inline` | Straight and circular boundaries change far fields with the same feed. For the straight boundary, GN F3–6 and a separate GD agree on the printed feed and total gains. Modes 4–6 use the same eight-wire screen. At the horizon the doubles often print −999.99 dB where Sun-4 gives small finite power, for example −141.69 dB. |
| `normalize1` through `normalize5` | Perpendicular offset wires driven in quadrature give five distinct printed normalization factors. In order these are −0.55, −1.69, −1.31, −0.87 and 7.00 dB. The last is an explicit F6. |
| `near_blank`, `near_one`, `ne_sphere`, `nh_sphere` | Bare NE prints the heading with zero points. Explicit unit counts give one. Spherical electric and magnetic grids give eight each with radius varying fastest. Sun-4 adds a peak column. |
| `receive2`, `receive3` | In the doubles the receiving normalizer is 0.0029226 A on segment 4. Sun-4 prints zero, segment 0 and six NaNs. Its sample-storage branch at S979 only stores PT 9, which S1102 excludes from normalization. It also sets the invalid-operation flag. |

The matrix's [source key](README.md#source-key-and-interpretation) names each source file. Differences in these probes describe the named build and flags. The two doubles have shared source history. Agreement between them supplies limited independent corroboration.

## Plot and other text files

[The public plot comparison](plots.tsv) reads the [Auerbach array](../models/free/funet-auerbach.nec), [RA10](../models/free/funet-ra10.nec), [RA20](../models/free/funet-ra20.nec) and [RA20×4 stack](../models/free/funet-ra20x4.nec) from the [public replay](../models/README.md). All use `PL 3 1 0 3`. The first has 722 rows, each of the others 362. Compare the first plot column with theta and the second with the printed total gain, preserving both cuts in order. Each source contributes two original-byte runs in [raw_plots.tsv](raw_plots.tsv) and three canonical or fixed-field runs. Across **9,040 plot rows** no gain differs from its own listing by more than 0.005 dB. Side-file hashes agree for the two double-precision builds and both spellings of each deck.

| Synthetic input | NEC2DX | NEC2D | Sun-4 |
| --- | --- | --- | --- |
| GE I2 = 1 | fort.8, 7 × 10 | fort.8, 7 × 10 | fort.8, 7 × 10 |
| GE I2 = 2 | fort.8, 7 × 10 | fort.8, 7 × 10 | fort.8, 7 × 6 |
| PL 1 1 or PL 1 2 | PLTDAT.NEC, 7 × 2 | fort.8, 7 × 2 | fort.8, 7 × 2 |
| PL 2 2 4 1 | PLTDAT.NEC, 2 × 7 | fort.8, 2 × 7 | fort.8, 2 × 7 |
| PL 2 2 5 1 | Empty | Absent | fort.8, 2 × 2 |
| PL 3 1 0 3 | PLTDAT.NEC, 3 × 2 | fort.8, 3 × 2 | fort.8, 3 × 2 |
| PL 3 1 0 4 | Empty | fort.8, 3 × 4 | fort.8, 6 × 5 |
| PL 3 2 0 4 | Empty | fort.8, 3 × 4 | Absent |
| PL 3 3 3 with RP 1 | Empty | Absent | fort.8, 2 × 3 |
| PL 4 or PL 5 with EX normalization | Empty | Absent | fort.8, 3 × 6 |
| PT 8 or PT 9 | Absent | Absent | fort.8, 3 × 5 |

Each size is rows × scalar columns and counts both parts of a complex number. Empty denotes a zero-byte PLTDAT.NEC. Sun-4's two writes at U204 and U211 both test I2 = 1. Their angle columns are reversed relative to each other. In the doubles PT 8 and 9 happen to enter the ordinary normalization path. They provide no equivalent receiving plot.

`plot_existing` places one sentinel row in the expected file before launch. NEC2DX keeps PLTDAT.NEC untouched and writes to fort.8 after the failed NEW open at X431. The other programs replace fort.8. A pre-existing listing is replaced in both doubles. Sun-4 fails opening it with status 2.

## Binary interfaces

**SOMNEC.** [grids.tsv](grids.tsv) uses relative permittivity 13, conductivity 0.005 S/m and 299.8 MHz. Each generator produced the same binary hash at both print settings. The [harness](../fortran/driver.py) checks record lengths, dimensions, finiteness and stored complex permittivity. The [lineage study](../lineage/README.md#ground-table) checks selected historic grid values for a separate soil.

| Generator | File | Bytes including markers | Flag 1 output |
| --- | --- | ---: | --- |
| somnec2d | SOM2D.NEC | 17,232 | SOM2D.OUT |
| somnec | fort.21 | 8,632 | stdout |

The `soil` case reads the verified table. Keeping the file and changing relative permittivity to 13.013 passes in all three solvers. Changing it to 13.0131 stops with diagnostic 11. These values bracket the relative threshold at 0.001. Missing SOM2D.NEC produces a listing message and exit 0 without a trailer. Sun-4 creates an empty fort.21 and reports EOF with exit 2. The generators' numeric flags and compiler-specific record layout remain part of the evidence.

**Numerical Green's functions.** `write` creates a seven-segment file using WG without an excitation. `read` uses its own copy in a fresh process with GF 1. All three reproduce the original printed dipole feed and total gains. `extended` adds a second wire and compares it to a direct two-wire deck.

| Build | File | Bytes | Extended via GF, Ω | Direct, Ω |
| --- | --- | ---: | --- | --- |
| NEC2DX and NEC2D | NGF2D.NEC | 2,296 | 38.6128 + j17.9337 | 38.6128 + j17.9337 |
| Sun-4 | fort.20 | 1,276 | 38.6129 + j17.9334 | 38.6128 + j17.9334 |

The doubles refuse to overwrite an existing NGF and fail to open a missing one. Sun-4 overwrites fort.20 on WG and creates an empty file before failing on a missing GF. It leaves empty fort.14 and fort.15 after the extended solve. All three reject FR, GN and WG on the restored structure. A load targeting the saved tag fails as an absent tag, diagnostic 26, since the search starts at the new segments. An absolute reference to the same segment triggers diagnostic 15. No claim is made about cross-build binary interchange.

## Diagnostics and open checks

[diagnostics.tsv](diagnostics.tsv) indexes all 46 conditions in [Part III, pp. 172–178](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=180). The numbers are editorial keys. The programs print messages. `stop` and `continue` are expected dispositions from the historical description or explicit program flow. `conditional` depends on the caller, and `verify` requires confirmation of disposition. Entry 19 mentions obsolete SS in the historical text. The [change list on p. 168](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=176) records its removal. Entry 40 names MAIN, while the segment check appears in DATAGN at DA241.

The probes identify 24 historical conditions by message text and preserve the channel. For example, Sun-4 sends the missing-GC message to stdout while both doubles use the listing. `file-open`, `grid-open` and `eof` are additional host or port outcomes. Inspect the retained raw messages before assigning equivalence to a different executable. The current matching rules handle one recognized incident per recipe.

Priority gaps include adverse but bounded input combinations, the remaining diagnostics, simultaneous plot and geometry switches, restored contacts and symmetry, out-of-core blocks, failure recovery and the full combinations of range, normalization, averaging, excitation, incidence and ground mode. Opposite incident handedness on the simple wire yields the same total pattern. Check complex fields and nonsymmetric models before declaring those options equivalent. Protect native references from dimension conflicts, including [normalized impedance](README.md#source-key-and-interpretation) and [Sun-4 networks](../fortran/README.md). The cancellation probe starts with no network and immediately clears the group. It never submits a network to the faulty Sun-4 solver.

## Reproduce

Use a trusted [reference build](../fortran/README.md) with the pinned compiler. From the repository root, choose a new output directory and run

```sh
python3 -B -S -m compatibility.contracts.probes --build .build/reference \
    --out .build/contracts-run --check
```

Add `--public .build/model-run` to the same command to check the four plot files after the [public replay](../models/README.md#reproduce). If it includes both original-byte variants, those are also checked. The evidence directories must use the same build. Omit `--check` to inspect a different local build without comparing frozen hashes.

The harness verifies executable digests, uses the [bounded driver](../fortran/driver.py) directly and stores the manifest, decks, input stream, listings, stdout, stderr, status and side files under the new directory. It accepts only its own reviewed recipes. It does not extend the wire pilot or provide a sandbox for untrusted programs or inputs. Only source, compact tables and hashes are tracked here.

In [probes.tsv](probes.tsv), `profile` and `case` identify the run directory. `input_sha256` is for the exact target bytes. `input_en`, `echo_en`, `trailer`, `status`, `nonfinite` and stderr `flags` are independent checks. `sections` is a set of heading markers and `feeds` contains tag/absolute segment/resistance/reactance in printed order. `normalizer` preserves printed factors. `near_rows` and `directions` count near-field and ordinary pattern rows. `total_db` includes total gains on grids of up to six samples. `listing_sha256` masks elapsed digits on the FILL and RUN TIME lines only.

`file`, `role`, `bytes`, `layout`, `file_sha256` and `extra` distinguish the principal side file and additional scratch or sentinel files. Binary layouts list payload lengths from the little-endian GNU sequential records with four-byte markers. A plot layout is rows × scalar columns. `input` means bytes supplied before launch remained unchanged. `created`, `retained`, `replaced` and `fallback` describe actual file effects. The saved evidence omits raw listings, executable files, compiler backtraces and downloaded originals.
