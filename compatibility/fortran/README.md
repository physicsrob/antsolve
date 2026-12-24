# Native Fortran references for NEC-2 compatibility

**Use NEC2DX for the default free-field comparison on qualified jobs.** Keep the older NEC2D as a wire-only comparison and the Sun-4 NEC-81 as a separate fixed-column, mixed-precision comparison. Pin the published 1981 listing and the edition of each example when interpreting differences. None of the three executables is a byte-for-byte recovery of the January 1981 program.

All three are native Fortran builds. No solver in this repository was modified. The [build record](build.json) identifies the input archives, members, source transformations, compiler, runtime, flags, compiler logs and executables by SHA-256. The [results](results.tsv) cover the same 96 jobs in each profile and six additional runs of a diagnostic build. The jobs use public examples and generic models only.

For the historical fixed-column target, see the [1981 Part II reconstruction](../printed/README.md) and its [wire comparison](../historical/README.md) against the fixed-reader NEC2DX control. It is a separate build from the three ports in this study.

## What ran

| Profile | Core / 64 | Heights / 14 | Networks / 6 | NBS / 7 | Guide / 1 | Order / 4 | Completed | Guarded |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `nec2dx` | 59 | 14 | 6 | 7 | 1 | 4 | 91 | 5 |
| `nec2d` | 55 | 14 | 6 | 1 | 1 | 4 | 81 | 15 |
| `nec81` | 62 | 14 | 0 | 7 | 1 | 4 | 88 | 8 |
| `nec81_30`, diagnostic only | — | — | 6 | — | — | — | 6 | 0 |

The two free-field executables produced **identical listings on all 81 common jobs** after removing just the timing records. Ten additional decks could run on NEC2DX because the archive already handles an active field at column 80. All 30 requested `GN 2` runs used freshly generated, checked grids. Two independent clean builds produced identical manifests and all 294 rows reproduced exactly on this host.

Here `guarded` means excluded before launching Fortran. `completed` means a successful process, final `EN` and runtime trailer, parseable feed rows and the expected angular grid for this fixture class when a pattern was requested. Completion alone establishes neither physical accuracy nor full report conformance. The counts are repeated runs across ports of the same code family. A separate public-model comparison is needed for surfaces and other cards beyond this [wire suite](../../benchmarks/README.md).

### Printed numbers and reference selection

| Job | NEC2DX, Ω | Sun-4, Ω | Published checkpoint, Ω |
| --- | ---: | ---: | ---: |
| [Free-space dipole, 21 segments](../../benchmarks/models/half.nec) | 84.8163 + j48.0086 | 84.8160 + j48.0066 | — |
| [Guide 1](../../benchmarks/guide/example1_free.nec), unloaded | 82.6979 + j46.3060 | 82.6979 + j46.3057 | [82.6979 + j46.3060](https://nec2.org/part_3/examples/ex1.out) |
| Guide 1, load applied after `XQ` | 92.6979 + j41.9407 | 92.6979 + j41.9404 | [92.6979 + j41.9407](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf#page=85) |
| [Guide 3, perfect ground](../../benchmarks/models/manual3_g1.nec) | 106.436 + j9.90546 | 106.436 + j9.90526 | [106.437 + j9.90578](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf#page=93) |
| [Guide 3, finite ground](../../benchmarks/models/manual3_g0.nec) | 111.117 + j11.0081 | 111.117 + j11.0080 | [111.117 + j11.0075](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf#page=95) |
| [Guide 5, transmission lines](../../benchmarks/networks/free/manual5.nec) | 42.3251 − j0.448449 | guarded | [42.3251 − j0.448449](https://www.nec2.org/part_3/examples/ex5.out) |

The [1996 WDBN 0.92 Guide 5](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf#page=105) prints 42.3249 − j0.448542 Ω, also the value in the [existing benchmark](../../benchmarks/results/manual.csv). Its difference from the online listing is small but real. Preserve the edition, run configuration and printed precision alongside a value. Guide 1 has two executions at the same default 299.8 MHz with one frequency heading. Guides 3 and 5 here use standardized pattern grids.

For each completed core job, match [PyNEC 2.4.1](../../benchmarks/checks.csv) by input style, tag and absolute segment. Compare the maximum over feeds of `abs(Zprinted / ZPyNEC − 1)` and the absolute difference in peak sampled total gain.

| Profile | Median relative Z | Worst relative Z | Cases above 0.001 | Largest peak difference |
| --- | ---: | ---: | --- | ---: |
| NEC2DX | 0.00014836 | 0.00170848 | `parallel_lines`, `horizontal_g1` | 0.004964 dB |
| NEC2D | 0.00014726 | 0.00170848 | `parallel_lines`, `horizontal_g1` | 0.004813 dB |
| Sun-4 | 0.00014485 | 0.00214897 | `parallel_lines` | 0.004964 dB |

The worst impedance case is `parallel_lines` in all three profiles. Both printed precision and numerical conventions matter. Fixed decks also round some coordinates. These observations give screening data without changing constants, tolerances or physics. Keep the printed `-999.99` null sentinel and the actual sample direction. For example, the Sun-4 near-null at θ = 90°, φ = 0° for `hf_02_g2` prints −141.51 dBi while both double-precision profiles print the sentinel.

### Execution order

The four [probes](pilot.py) keep the half-wave geometry and source, then issue the listed cards. Every `FR` starts a three-point sweep at 200, 250 and 300 MHz. `RP` requests five θ points at φ = 0°. The three Fortran programs agree.

| Cards after `EX` | Feed rows | Frequencies with an RP table, MHz | Peak gains, dBi | NE sections |
| --- | ---: | --- | --- | ---: |
| `FR RP` | 3 | 200, 250, 300 | 1.93, 2.04, 2.18 | 0 |
| `FR XQ RP` | 3 | 300 | 2.18 | 0 |
| `FR XQ FR RP` | 6 | 200, 250, 300 | 1.93, 2.04, 2.18 | 0 |
| `FR NE XQ RP` | 3 | 300 | 2.18 | 3 |

The original [MAIN, MA786–788](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36) resets the frequency count before returning to card processing. Preserve a sequence of execution and output events, including the selected frequency of each table. Counting frequency headings or getter calls misses these distinctions.

### Ground results depend on the implementation

The [reconstructed height decks](../../benchmarks/heights/free/) use a 20 m dipole with 21 segments at 7.15 MHz, εr = 13 and σ = 0.005 S/m. Across all 14 `GN 0` and `GN 2` cases, the largest difference between the two free-field runs and Sun-4 is 0.002702 Ω. The [published NEC-81 column](https://udel.edu/~mm/nec5/dipoleHgtSweep.html) still disagrees materially at three heights for `GN 2`.

| Height | NEC2DX, Ω | Sun-4, Ω | Published, Ω |
| --- | ---: | ---: | ---: |
| 0.02 λ | 77.5447 + j9.79095 | 77.5448 + j9.79224 | 72.4 − j9.2 |
| 0.05 λ | 54.4524 − j17.5745 | 54.4525 − j17.5747 | 52.7 − j19.1 |
| 0.50 λ | 62.4786 − j41.1151 | 62.4786 − j41.1136 | 69.0 − j43.4 |

The lowest-height reactance sign agrees with [the prior PyNEC study](../../research/ground.md). The [author's archived Python conversion and a later wheel](../ground_reference/README.md) reproduce all 42 values in the published NEC-81 columns. The upstream input files give the same three discrepancies when submitted to NEC2DX. Feeding the Sun-4 grid to Python leaves every displayed GN 2 value intact. The exact publication executable, individual source contributions and physical accuracy remain separate questions.

## Provenance and limits

The historical specification here is Burke and Poggio, *Numerical Electromagnetics Code*, UCID-18834, [Part II, January 1981](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf). Its [MAIN listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=24) dates the source to April 1980. [MA66–68](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) set `LD=300` and `IRESRV=4000`. [MA139–140](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=26) read [format 136, `A2,I3,3I5,6E10.3`](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=36). [DATAGN, DA272](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=99) uses `A2,I3,I5,7F10.5` for geometry. This gives a fixed 80-column specification. The archived ports below use later dialects.

Two manual fingerprints used in the audit follow. The PDFs are unnecessary for rerunning the pilot.

| [FUNET archive](https://www.nic.funet.fi/pub/ham/antenna/NEC/) | SHA-256 |
| --- | --- |
| [Part II listing](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf) | `c4c631b86ee6b4f1d4b8d6add4687a515ead0551a6e17b196b78d3361c0dd403` |
| [Part III, 1996 WDBN 0.92](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt3.pdf) | `bd2d988654054a0b08b14b233cf8a159cc75043b9aaebd008a52e093a7b28caf` |

### Source families

* **NEC2D** comes from [nec2_src.tar.Z](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2_src.tar.Z), listed as Fortran source in the [archive catalogue](https://www.nic.funet.fi/pub/ham/antenna/NEC/swindex.html). The file keeps the 1980 header, adds a 1985 double-precision conversion and uses a July 1987 free-field `PARSIT` reader. The active readers are `READGM` and `READMN` despite unused fixed-format statements in the source. The included `MAXSEG` is 1000.
* **NEC2DX** comes from [nec2dx_src.zip](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2dx_src.zip). Ray Anderson's build notes are dated April 22, 2002. The source records a 1995 change to matrix storage and `FACTR`/`SOLVE` and an April 2002 increase in load capacity. It has a separate 5000-segment include file. Its reader and patch handling differ from the older double-precision port. Both use the double-precision `somnec2d.for` bundled here, carrying J. Bergervoet's 1995 change notes.
* **Sun-4 NEC-81** comes from [nec81.tar.Z](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec81.tar.Z). Its header identifies D. Pinion's December 1988 v2.2, R. Adler's extensions and P. Kotilainen's 1990–91 work. The [port notes](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec81.readme.txt) describe larger dimensions. This is a NEC-2 derivative with mixed precision, including single-precision complex matrix storage. Ground grids come from [somnec.tar.Z](https://www.nic.funet.fi/pub/ham/antenna/NEC/somnec.tar.Z). [G. Christianson's 1994 notes](https://www.nic.funet.fi/pub/ham/antenna/NEC/somnec_readme.txt) describe his transcription and file interface.

### Why several jobs are excluded

* The pilot limits straight-wire jobs to 1000 segments, keeping the Sun-4 `IRESRV=1000000` matrix in core. Its `LD=3000` alone does not establish out-of-core reliability. Both 1066-segment reflectors are excluded across all profiles.
* NEC2D reads a padded `A80` record. `UPCASE` returns its full declared length. In the original archive member `nec2d.f` line 7598 the final active field uses the undefined `TOLCOL`. A trailing space, comma or `!` terminates the token earlier. NEC2DX line 7571 uses `TOTCOL` correctly. Both still have a 20-byte numeric buffer and may append a decimal point to real tokens. The runner guards these boundaries without truncating fields or silently rewriting free input.
* The Sun-4 geometry format in `datagn.f` is `A2,I4,I5,7F10.5`, spanning **81 columns**. For these audited fixed decks only, insert one space after `GW` and `GE` to widen the first integer. Keep the control records unchanged. Both the original and resulting bytes are hashed. A successful Sun-4 run cannot certify parsing of the original 80-column deck.
* The Sun-4 `NX` branch in `mainsa.f` returns to the output open with `STATUS='NEW'` on an already open file. GNU Fortran rejects this. Keep `NX` out of that profile. Normalized receiving patterns and normalized far fields also need separate checks.
* On the initial Sun-4 network trial all six `NT`/`TL` jobs terminated with signal 11. In `netwk.f` the matrix and associated arrays still have extent 30 while `NDIMN=100`. The [original dimensions](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=382) tie the network limit, leading dimension and storage together. The normal profile now skips all network jobs. The separately identified `nec81_30` control restores only the two capacity declarations to the commented defaults, `NDIMN,NDIMNP=30,31` and `LOADMX,NSMAX,NETMX=30,30,30`. All six finish, peak gains agree at printed precision and the largest feed difference versus NEC2DX is 0.00740 Ω. Never substitute this control silently.

### Surface patch warning

**Exclude NEC2D from patch validation.** The 1981 [CMSW SW19–20](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=70), [PCINT PC8–9](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=286) and [UNERE UN10–11](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=356) use `EQUIVALENCE` to share the six tangent components. In the downloaded `nec2d.f` those statements are commented out in seven routines, starting on lines 1647, 1738, 4998, 6076, 6637, 6930 and 8834. GNU Fortran also warns that `/DATAJ/` has inconsistent sizes, 248 and 240 bytes, with `PGND` in `PCINT` and `IPGND` elsewhere.

The built NEC2D symbol table shows seven distinct static `t1xj` locals. An object-only diagnostic compile with automatic locals flags uninitialized tangent components in `PCINT` and `UNERE`. NEC2DX and Sun-4 retain the active aliases. These differences identify a source-port risk. Use the preserved alternative and published surface examples to investigate it. The pilot makes no change to patch handling and rejects patch cards.

## Reproduce the experiment

From the repository root use Python 3.10 or newer, GNU `gzip` with Unix compress support and GNU Fortran. The pilot uses the Python standard library and [the repository's feed-row reader](../../experiments/check_reports.py). No PyNEC installation is required to compare against its saved checks.

```sh
python3 -m unittest tests.test_fortran_reference
python3 -m compatibility.fortran.build --fetch --output .build/reference
python3 -m compatibility.fortran.archived --build .build/reference --output .build/fortran-pilot
```

The distributed decks now start with source credits. Fortran echoes those
comments in the listing. The `archived` command checks and removes only the
added credit block before replay so both the input and listing hashes still
refer to the original experiment. Run `compatibility.fortran.pilot` directly
to use the distributed decks with their credits in the output.

The first command checks the evidence offline without a compiler. The second downloads only missing inputs to `.build/acquisition`, verifies SHA-256 before unpacking and selects source members by name. Use `--fc gfortran-13` to choose a compiler. For an offline build, put the four pinned archives from [build.json](build.json) in the cache under their original names and omit `--fetch`. Use `--cache PATH` to share them between worktrees. A mismatch stops the build. Both build and pilot require fresh output paths so prior artifacts remain inspectable.

For the measured Ubuntu 24.04 x86-64 environment the compiler was absent. We used matching installed GCC 13, binutils 2.42, `libgfortran5` 14.2.0 and two verified [Ubuntu compiler packages](https://archive.ubuntu.com/ubuntu/pool/main/g/gcc-13/). Shell networking was unavailable, so the research run populated the cache through normal browser downloads. The package digests were checked against local Ubuntu package metadata. The following alternative unpacks the pinned compiler and development files in the build directory without system installation.

```sh
python3 -m compatibility.fortran.build --noble --fetch --output .build/ubuntu-reference
cmp compatibility/fortran/build.json .build/ubuntu-reference/build.json
python3 -m compatibility.fortran.archived --build .build/ubuntu-reference \
    --output .build/ubuntu-pilot --check
```

The optional `--noble` route needs `gcc-13` version `13.3.0-6ubuntu2~24.04.2`, `dpkg-query`, `dpkg-deb` and the host runtime. For offline use, cache each `package_urls` entry under its short key plus `.deb` and omit `--fetch`. When that package version is unavailable, use the installed compiler route and save its new manifest. The exact manifest and table checks are host-specific. Review numeric results, card order and report differences separately on other hosts.

### Build adaptations

[build.py](build.py) normalizes CRLF and applies the following host adaptations to fresh copies. There are no source or binary redistributions in this folder.

* Replace NEC2D VAX `READONLY` with `ACTION='READ'` and use its documented no-op file-error stub. Replace platform clocks with `CPU_TIME` in NEC2D, NEC2DX and SOMNEC2D. For NEC2DX, give the archived lowercase include file the uppercase filename expected by the code in its own source directory.
* Remove Sun-4 debug directives and self-assignments, including writes through compiler constants. Use generic `INT` for a real argument of the wrong kind for `IFIX`, and `TRANSFER` for a four-character word. Replace `ACCEPT` with `READ` in the single-precision SOMNEC.
* All targets use `-std=legacy -O0 -fno-align-commons -fno-automatic -ffp-contract=off -ffixed-line-length-72`. The final flag sets the Fortran **source** width. The NEC2DX build notes explicitly require static local storage. For the double-precision family add `-fdefault-real-8 -fdefault-double-8`, making default real constants match double-precision arguments without promoting double precision to 16 bytes. Otherwise GNU diagnoses 4-byte actuals passed to 8-byte arguments. Sun-4 uses `-fdec-char-conversions` and preserves the original mixture of kinds.
* Inspect `*.log` files in the build directory. Besides the NEC2D block-size warning, the Sun-4 port has legacy argument-rank warnings and SOMNEC2D has a prompt-format warning. The single-precision SOMNEC can report underflow and denormal flags on stderr. Retain the diagnostics even when the run completes.

To reproduce the patch-storage diagnostic with the private compiler, run the following after the Ubuntu build. This compiles an inspection object only. The executables and measured flags stay unchanged.

```sh
nm --defined-only .build/ubuntu-reference/nec2d | grep ' t1xj\.'
(
    cd .build/ubuntu-reference/sources
    ../toolchain/usr/bin/x86_64-linux-gnu-gfortran-13 \
        -std=legacy -O0 -fno-align-commons -ffp-contract=off -ffixed-line-length-72 \
        -fdefault-real-8 -fdefault-double-8 -Wall -Wuninitialized \
        -c nec2d.f -o ../inspection.o 2> ../inspection.log
)
grep 'uninitialized' .build/ubuntu-reference/inspection.log
```

### Process and artifact contract

Use [driver.execute](driver.py) only for audited jobs. Its guards cover this fixture set. They do not validate arbitrary NEC geometry or provide a security boundary. The pilot also limits sources, loads, networks and distinct network terminals to 30 each. It omits numerical Green's functions, out-of-core storage, normalized pattern options and other unqualified jobs.

```python
from pathlib import Path
from compatibility.fortran.driver import DX, execute

deck = Path("benchmarks/heights/free/hf_02_g2.nec").read_bytes()
listing = execute(Path(".build/reference"), Path(".build/height-example"), DX, deck)
```

Each job gets a new directory. The solver reads `case.nec\ncase.out\n` on stdin. The listing is `case.out`. Short relative names also fit the 31-character Sun-4 filename fields. For `GN 2` the driver requires a single positive soil definition and one explicit positive frequency in MHz with count one. It first runs the matching table generator in the same isolated directory.

| Profile | Generator | Example stdin, escaped LF | Table on this host |
| --- | --- | --- | --- |
| NEC2D and NEC2DX | `somnec2d` | `13.0 0.005 7.15 0\n` | `SOM2D.NEC`, 17,232 bytes |
| Sun-4 | `somnec` | `13.0\n0.005\n7.15\n0\nfort.21\n` | `fort.21`, 8,632 bytes |

These unformatted Fortran records depend on precision, byte order and record framing. Check both record markers, all 1,068 complex grid entries for finiteness, the three grid shapes and the stored complex permittivity against `εr − j σ (299.8 / fMHz) 59.96` within 10⁻⁶ relative. The ratio alone cannot uniquely identify frequency and conductivity. Generate a fresh file from the actual request each time. Never share a table by filename alone or silently split a legacy multi-frequency job into independent jobs.

The driver checks binary hashes against the local manifest before launch. Each process has a 20-second timeout, separate stdin, stdout, stderr and status records. A zero exit status can accompany an early Fortran `STOP`, so require the final card echo and trailer. A ground request must produce the Sommerfeld heading. A successful job's `hashes.json` records raw artifact hashes and the build-manifest hash.

In [results.tsv](results.tsv), `original_sha256` covers repository bytes or a generated probe. `input_sha256` covers the actual file given to the executable. `listing_sha256` removes whole timing records starting with `FILL=`, `CP TIME TAKEN FOR FACTORIZATION` or `RUN TIME =` after left trimming for the prefix test. All other report bytes, including spaces, remain significant. Frequencies are rounded listing labels. `pattern_MHz` associates each pattern with its latest frequency heading. Repeated feeds use `|` separators and retain tag, absolute segment, R and X in order. The extractions are specific to these unnormalized RP grids.

The local build-manifest SHA-256 is `8c6f1d3be9f4412cfb80c6ac0dc910780e77b9193204f015db1301a502d11715`. The results-table SHA-256 is `e8bbe17f296a35bcd394fc1e6fb3cdced4b47a4e6695b1f8465cd7b03edb5b56`.
