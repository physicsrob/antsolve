# Backward compatibility is a set of contracts

A legacy program observes more than input impedance. It may select a wire by tag, change one card after a solve, read a subsequent section by column number, or associate patterns with a frequency by their order of appearance. The backend must preserve each of those behaviors under a named target. The [User's Guide](https://nec2.org/part_3/toc.html), a specific executable build and outside consumers all supply evidence.

## What actually ran

| Evidence | Coverage | What it establishes |
| --- | --- | --- |
| PyNEC 2.4.1, direct API | 64 canonical configurations, plus sweeps and printed checkpoints | Numerical behavior of this build and its API state transitions |
| Instrumented copy of the same build | 64 matrices, excitations, basis maps and coefficients | Where two implementations first diverge, with a separate uninstrumented control |
| Legacy integration on NumPy and PyTorch | 59 of 64 configurations each | In-memory parity on the core wire subset |
| [PyTorch with optional CPU operator](pytorch.md) | 59 core and 192 subsequent cases, plus [132 reports](../benchmarks/results/torch_listings.csv) | Numerical dispatch and printed sections checked with the same decks and reference |
| Post-development NumPy sample | 192 variations in 12 families | Agreement under new dimensions, orientation, excitations, frequency and soil parameters |
| User’s Guide example 1 execution trace | One job in two input formats, 13 published checks per format | Two triggers with persistent source and a new load, charge and near fields |
| E and H via PyNEC API | 399 points each in nine free-space cases | Off-axis, ordinary thin-wire [near fields](numerics.md) |
| Direct spectral ground study | Remaining five GN 2 configurations in separate experiments | A physically motivated comparison, outside the numerical parity tally |
| Serialized decks → study parser → PyNEC | 64 × 2 | Effect of input representation on the reference calculation |
| Serialized decks → study solver → selected report sections → study scanner | 59 × 2, plus 7 × 2 NBS | Combined rounding and solver effects across 132 reports |
| GNU Fortran run-time I/O | 856 non-comment records in 92 fixed-column decks and 132 reports | Independent fixed-field decoding and formatted output on shared values. No NEC-2 Fortran program is involved. |
| C++ geometry-line decoder in the pinned wheel | 423 free-format GW/GE records, then the same count in the other dialect | Geometry records interpreted correctly in the intended format and silent changes possible with the wrong format |
| Existing C++ result writers | 71 cases, including 66 with a second numerical implementation | Numeric row widths, exact string comparison and component differences |
| Networks and transmission lines | Six extra problems × two serializations | Terminal current, circuit loss, impedance, pattern and a network-fed published antenna |
| Published NEC examples | 12 impedances and two plane-wave scattering samples spanning seven examples | Independent numerical anchors, including reference-only features |
| W4RNL published values | 12 printed port checkpoints within 20 configurations | Radius and extended-kernel sensitivity |
| NBS measurements | Six Yagi comparisons with uncertainty and a dipole reference | External physics check, including discrepancies |

One live reference is the major limitation. There was no local Fortran NEC-2, nec2c or OpenNEC executable and the shell could not reach package hosts. There was no third-party report reader in the test environment. The additional C++ calls use the same PyNEC build. They exercise real record reading and report formatting on selected sections. They provide no independent solver or consumer. The official procedure and observed PyNEC behavior can differ.

## Which decks run through which path?

The two [deck collections](../benchmarks/README.md) contain **92 jobs in two formats**, or 184 input files. The ordinary [single-job reader](../experiments/reference/deck.py) can read 85 jobs per format. The [wire solver](../experiments/tensor/wire.py) can prepare 73 of those 85. The twelve remaining jobs request GN 2. The other seven jobs have their own interpreters. The counts below refer to distinct jobs before serialization.

| Collection | Jobs | Single-job reader | Wire solver via that reader | How we checked it |
| --- | ---: | ---: | ---: | --- |
| [Core](../benchmarks/inventory.csv) | 64 | 64 | 59 | 50 free-space, seven perfect-ground and two simple-ground cases. Five GN 2 cases have reference data and [separate ground checks](ground.md). |
| [NBS](../benchmarks/nbs/README.md) | 7 | 7 | 7 | The folded dipole and six Yagis also enter the report comparison. The range measurements test a separate physical question. |
| [Height sweep](../benchmarks/results/height_sweep.csv) | 14 | 14 | 7 | Seven heights, each with GN 0 and GN 2. Compare impedance and zenith gain using the [height study](../experiments/reference/height_sweep.py). |
| [Networks](../benchmarks/networks/free/manual5.nec) | 6 | — | — | [Network reader](../experiments/reference/networks.py) handles a contiguous TL or NT group between FR and EX. [Terminal responses](../experiments/tensor/responses.py) account for the circuit current. |
| [Guide example 1](../benchmarks/guide/example1_free.nec) | 1 | — | — | The [guide interpreter](../experiments/reference/guide.py) handles the zero tag, XQ, later load and near-field request as two ordered solutions. |

The **132 reports per solver** come from the 59 supported core cases plus seven NBS cases, in two formats. The [NumPy](../benchmarks/results/pipeline.csv) and [PyTorch](../benchmarks/results/torch_listings.csv) tables cover the same inputs. The core [132 feed checks](../benchmarks/checks.csv) are a different count. They cover all 64 core jobs in both formats, including two jobs with a second feed, using the reference engine.

### What the ordinary reader and solver require

- **Geometry.** The reader skips CM and CE comments. It expects positive wire tags, constant-radius straight GW wires with positive segment counts and one GE before the controls. GE selects zero for free space and one for the tested ground cases. The tensor model connects coincident endpoints and has a special case for a wire ending at a perfect ground plane. See the [near-join measurements](../benchmarks/results/junctions.csv) before relying on imported geometry.
- **Excitation and frequency.** Use one positive frequency in MHz on FR and one or more distinct nonzero EX 0 voltage drives. Source segment numbers are one-based within a tag. [Batched frequency experiments](speed.md) construct the sweep in code. Multi-frequency FR decks need the proposed ordered interpreter.
- **Materials.** The loader supports LD 0 series RLC and the high-conductivity approximation of LD 5. The solver rejects LD 5 outside its implemented branch. The tested EK cases use equal radii. GN 2 can be read for the reference engine. Constructing a tensor plan for it raises an explicit error.
- **Output.** Use the fixture RP grid starting at 0°, with 3° steps in θ and 6° in φ, then EN. There are 61 × 60 samples in free space and 31 × 60 over ground. Other grids can be requested directly via the field API. The general deck path for arbitrary RP, NE, NH, multiple executions, patches and scattering remains open.

## A runnable backend slice

```python
from pathlib import Path
from experiments.reference.listing import render

text = Path("benchmarks/models/half.nec").read_text()
report = render(text, style="free")
Path(".build/half.out").write_text(report)  # create .build first
```

`render` uses NumPy by default and calls no legacy solver. For PyTorch, build `make .build/fused.so`, import `cpu_plan` from `experiments.tensor.torch_op` and use `render(text, style="free", plan_factory=cpu_plan)`. This second path passed the report comparison on the same 132 inputs. It converts to host arrays at the report boundary. It supports the declared fixture grammar with ordinary voltage sources, thin wires and selected EK and LD combinations, free space, perfect ground and the tested reflection approximation. The [writer](../experiments/reference/listing.py) emits frequency, input-parameter rows, segment currents and locations, power budget and the unnormalized total and major/minor radiation pattern including polarization and complex fields as magnitude and phase. A ground case with nonpositive accepted power is rejected instead of emitting a misleading normalized gain.

The result is a **report fragment**. It omits original banners, deck echo, full structure listing, warnings, page breaks, timing and other sections. The [reader](../experiments/reference/pipeline.py) uses separate fixed-column slices. It checks the reported ports, current real and imaginary parts, input power, angle ordering, complex field components and total gain. It does not independently qualify every polarization or loss column. Three polarization states and two circular senses have separate unit tests. No claim is made about acceptance by a specific downstream program.

### Reading and writing records

The [parser and serializer](../experiments/reference/deck.py) have two explicit input styles, `free` and `fixed`. Each file is a single job with CM/CE comments, straight constant-radius GW wires, GE, selected EK/LD/GN, one FR, one or more distinct tagged EX 0 drives, a standard RP grid and EN. Integers occupy columns 3–5 and 6–10 on geometry cards. Control cards also have integer fields at 11–15 and 16–20. Reals are ten columns wide in fixed input. The subset is intentionally narrow and does not implement the general language, arbitrary comments, implicit defaults or dialect detection.

The canonical test constructors use metres and MHz at the boundary. All printed card lines fit in 80 columns. Fixed real fields can touch. A naïve split on whitespace can turn two numbers into one. A separate failure appeared in the first free-field serializer. Choosing a precision independently on each line changed two shared endpoints on a folded wire by a tiny amount and broke exact connectivity in the new reader. The writer now reuses a consistent spelling for each shared coordinate within the width budget. Tests compare the connection graph before and after serialization on 142 single-execution inputs from the core and NBS suites. A general reader must also test how the target engine joins *nearly* coincident endpoints.

The classic [example 1](https://nec2.org/part_3/examples/ex1.out) antenna input row has two six-column integers and nine scientific fields of width 12, with five places after the decimal. A negative field can touch the preceding exponent. The [Fortran listing](https://github.com/yeti01/nec2/blob/master/nec2dxs.f) supplies the widths for selected current and pattern rows. The study uses 120 characters for the input row, 93 for current and 120 for the RP row. These are specific format choices. Other executables change spacing, exponent style, print precision and null conventions. In particular, `EX 0 2 11` on [phased](../benchmarks/models/phased.nec) refers to segment 11 within tag 2. Its report row uses absolute segment 32.

### Testing fixed fields with GNU Fortran

The [record experiment](../experiments/reference/fortran_records.py) executed internal formatted READ and WRITE operations in GNU Fortran’s runtime. We used the format widths and scales from the [double-precision listing](https://github.com/yeti01/nec2/blob/master/nec2dxs.f), including its geometry format 42 and control format 136. This checks what those descriptors do. An executable can preprocess the line, use a different grammar or bypass a descriptor.

For each [input deck](../benchmarks/results/fortran_cards.csv), the study reader decoded the specified dialect. Independently, the GNU runtime read the same bytes as fixed records. We skipped CM and CE comments and included the final EN. With correctly selected fixed input all 423 geometry and 433 control records across 92 files produced the same character, integer and floating-point values. In the wrong-dialect control, 331 free geometry records and 326 free control records failed to parse. The remaining 199 matched. We never supplied those mismatched inputs to a solver.

A real token `3` in a ten-character field gives 0.00003 under F10.5 and 0.003 under E10.3. `3.` gives three under either descriptor. The initial fixture decoder treated all three fields as the integer value three. The fixed reader now handles blank-null fields, implied decimals, D exponents and exponent signs without an E. The free reader still treats `3` as three. [Runtime tests](../tests/test_fortran.py) include both positive and malformed controls.

For [output](../benchmarks/results/fortran_rows.csv), we supplied the same unrounded NumPy results to the study and GNU writers. This isolates formatting from the differences between two mathematical calculations. GNU Fortran read every selected numeric row of the 132 prototype reports. Both writers emitted the same 136 source rows and 450,720 pattern rows, byte for byte. All 8,132 current rows were numerically equal and every one differed as text. The historical profile emits `.02381`, while this GNU runtime emits `0.02381` in the same nine columns. With `render(text, style="free", leading_zero=True)` all 8,132 current rows matched exactly. This option affects only the coordinate and length fields. These counts exclude banners and headings. A third-party program must still identify and interpret the sections.

### The C++ text path in an actual solver

The [diagnostic bridge](../experiments/reference/text_io.cpp) calls the existing GW/GE record parser and three result writers exported by the pinned PyNEC library. The [driver](../experiments/reference/text_io.py) passes only the generated wire records into the C++ parser. The control section still uses our small decoder and the usual Python calls. The reader is a free-field reader, so sending it fixed-column input is an intentional negative test. [Geometry results](../benchmarks/results/cpp_geometry.csv)

| Geometry records | Same fields | Changed without a parser error | Exception |
| --- | --- | --- | --- |
| Free input | 423 | 0 | 0 |
| Fixed input to the same free-field reader | 235 | 86 | 102 |

For example, adjacent coordinates in [fan_30](../benchmarks/fixed/fan_30.nec) can appear as `0.-.10959292`. The free-field parser can skip a coordinate and return a zero radius. No such mismatched geometry was supplied to a solve. Require an explicit dialect when both interpretations are possible. A fallback based only on whether the first parser threw an exception is unsafe.

We collected the existing C++ antenna input, wire current and pattern tables for all 64 free-field core decks plus seven NBS decks. Their numeric row widths were 118, 97 and 119 characters, including the trailing space on a current row. We implemented [this second numeric format](../experiments/reference/cpp_rows.py) using the NumPy solution. The [row-level comparison](../benchmarks/results/cpp_reports.csv) covers the 59 eligible core models and all seven NBS decks. Excluding headers and line terminators, the results were

| Section | Byte-for-byte identical | Numerical comparison |
| --- | --- | --- |
| Inputs | 68 / 68 | Voltage, current, impedance, admittance and power match at printed precision |
| Segment currents | 3,981 / 4,066 | All rows equal as numbers. Signed zero in coordinates can change the bytes. |
| Radiation patterns | 175,000 / 225,360 | Total gain equal at 225,359 directions. Reconstructed complex fields agree to better than 1.27e−11 in per-case relative norm. |

The sole total-gain difference was on `grid` at θ = 90°, φ = 180°, where the C++ solver prints −184.26 dBi and the prototype −184.10 dBi. Across the 221,088 directions within 60 dB of the respective reference peaks, total and major gains, axial ratios and sense match at printed precision. Minor gain also matches wherever that component exceeds the same absolute cutoff. Compare tilt modulo 180° away from circular polarization. At the two poles of `loop_32` with φ = 0°, the two printed tilts differ by 0.01°. The computed absolute value is 84.3750000001°, right on a rounding boundary. The test retains these two disagreements and checks the unrounded value against the C++ writer’s half-unit interval with a 1e−8° margin. A change of zero sign in the tilt column alone occurred on 37,625 rows. Phase can change appreciably at a component null. These observations motivate a separate byte test even after the complex fields agree.

The [portable checker](../experiments/check_reports.py) read all 64 sets of C++ core input and pattern tables against the free-field pack and 118 prototype reports against their respective input styles. In a separate offline check, the extracted kit read 64 free and 64 fixed sets of C++ tables through both the ZIP and the expanded folders. The largest relative impedance error was 4.65e−5 or less, and the worst peak difference was below 0.005 dB. Fixed decks were decoded by our reader before calling the PyNEC API. The checker verifies source identity and order, voltage, current, impedance, power, angle counts and order, peak and integrated gain. It does not certify unsupported sections. This tool belongs to the study. A downstream reader maintained by a different project is still required for qualification.

### Explicit decimals and endpoint connections

The [control-card specification](https://www.nec2.org/part_3/control.html) calls for a decimal point in each real field. The [NEC-81 port’s comparison against Fortran](https://udel.edu/~mm/nec81/fidelity.html) documents the effects of implied decimal places. All real fields in both deck styles now contain explicit decimal points, including zero, angles and exponential mantissas. This trades a few digits of coordinate precision for less ambiguity within 80 columns.

A separate [204-case study](../benchmarks/results/junctions.csv) varied the gap between two collinear 0.25 m arms of a split dipole. The lower wire has 10 segments and the upper wire 10 or 15. A unit source sits on the lower wire’s last segment. We tried 17 gaps from zero to 40 μm, three rigid orientations and both record orders. The 10 μm radius and very small gaps deliberately stress the connection rule. The resulting port values illustrate software behavior, with no claim of physical accuracy for such gaps.

For this wheel and this pair of wire ends, each segment appears to accept the other end when `|Δx| + |Δy| + |Δz| < 0.001 × segment length`. The sample avoids equality ties. Where both ends accept, the two tips move to their midpoint. Where neither accepts, the wires remain separate. When only the longer segment accepts, the library raises an exception with no useful diagnostic. The [two-tip model](../experiments/reference/junctions.py) predicts all 104 joins, 68 open gaps and 32 exceptions. After splitting into elementary segments and moving just the two endpoints, the largest relative matrix norm error was 6.52e−12 and the largest relative port difference 6.93e−11.

For two 25 mm end segments and a 20 μm gap along z, the reference joins the wires and gives 78.19 + j44.50 Ω. Rotate the same geometry by 45° in the x–z plane. The sum of the absolute coordinate gaps is now about 28.3 μm, so the wire ends stay separate and the feed becomes 35.44 − j7,304.65 Ω. In the asymmetric mesh the 20 μm axial gap triggers an exception. The main tensor implementation uses exact coincident endpoints. This extra test uses an explicit preprocessor for the two-end case only. A production compatibility profile needs targeted tests of rotated structures, unequal segment lengths, interior wire contacts and multiple near-neighbors. In a typed API prefer explicit connectivity with diagnostics for near misses.

### Three different rounding experiments

| Largest error | Free | Fixed |
| --- | --- | --- |
| Input effect on complex port norm | 6.96e−10 | 7.43e−8 |
| Input effect on current norm | 6.94e−10 | 7.78e−8 |
| Input effect on gain outside deep nulls | 7.29e−9 dB | 1.18e−6 dB |
| Port-row print and parse, relative | 4.67e−6 | 4.67e−6 |

These [128 runs](../benchmarks/results/roundtrip.csv) serialize, read and replay the job through the same reference API. Separately the [full experimental pipeline](../benchmarks/results/pipeline.csv) starts from the serialized inputs, runs the study solver, prints and reads the sections and compares against full precision reference arrays from the original model. Across 118 core reports the worst port norm difference was 4.67e−6, current 3.09e−5, field 6.06e−5 and total gain 0.0050 dB. The 14 NBS reports reached 0.0094 dB on the same gain metric, including geometry truncation. The 132 reports contained 450,720 directions. Compare the complex fields before scoring gains in dB. Treat near-null phases and angle ties separately.

## Stateful execution

The [control cards](https://www.nec2.org/part_3/control.html) make the input an ordered program. The [frequency card](https://nec2.org/part_3/cards/fr.html) requires a fresh FR to repeat a completed sweep. The [execution card](https://www.nec2.org/part_3/cards/xq.html) and field requests can request computation at different stages. In this test PyNEC's API was exercised directly. The observations below are properties of that implementation and these exact sequences. [Invocation counts](../benchmarks/results/execution.csv) and [frequency order](../benchmarks/results/frequency_order.csv)

| Operations in order | Observation |
| --- | --- |
| XQ, RP, RP, XQ at one frequency | One assembly, one factorization, one backsolve, two pattern calls |
| Then change EX and request XQ | One extra backsolve, factors retained |
| Then change LD and request XQ | Another assembly, factorization and backsolve |
| FR for three frequencies, NE, XQ | NE deferred the solve until XQ. A single-frequency NE triggered a solve immediately. |
| FR, RP | 200, 250, 300 MHz |
| FR, XQ, RP | Three returned patterns all labeled 300 MHz, identical sampled broadside response |
| FR, XQ, FR, RP | 200, 250, 300 MHz again |

The last-frequency duplication is a candidate PyNEC quirk. Do not require all implementations to reproduce it. A typed API can make frequency labels and observation identity explicit. The legacy interpreter needs conformance tests for sequences, state after execution, new-job behavior, duplicate excitations and error exits.

### An input with two different solutions

The [free](../benchmarks/guide/example1_free.nec) and [fixed](../benchmarks/guide/example1_fixed.nec) forms of [User’s Guide example 1](https://nec2.org/part_3/examples/ex1.html) use a separate [trace interpreter](../experiments/reference/guide.py). The free form also tests comma separation and the omitted GE fields. In both versions the wire has tag zero. A unit voltage on absolute segment 4 remains active through two executions at the historical default of 299.8 MHz.

1. XQ executes the unloaded wire, with a published impedance of 82.6979 + j46.306 Ω.
2. LD inserts a series RLC load at the feed. PQ asks for charge. NE triggers another solution, now 92.6979 + j41.9407 Ω, and samples 15 points at one wire radius from the axis.

The [printed reference](https://nec2.org/part_3/examples/ex1.out) supplies [13 checks per style](../benchmarks/results/guide.csv) covering both feeds, power budgets, current, charge and electric field phasors. The largest relative difference over these checks is 1.73e−4. Holding wavelength at the historical 1 m as a diagnostic reduces it to 4.04e−5. This trace exercises a text input and numerical outputs. `render` still handles only the single-execution grammar above.

## What independent published numbers say

[manual.py](../experiments/reference/manual.py) reconstructs the seven [User's Guide examples](https://nec2.org/part_3/toc.html) as physical cases using the reference API. The broad harness includes an unloaded and loaded dipole, current-slope discontinuity excitation and conductor loss, a thick vertical wire over two grounds, a wire/box junction, a transmission-line-fed log periodic, two feeds on a patch cylinder, and plane-wave excitation. See the [complete guide scan](https://www.manuallib.com/download/2023-11-16/NEC-2%E6%89%8B%E5%86%8C%EF%BC%8C%E7%AC%AC%E4%B8%89%E9%83%A8%E5%88%86%EF%BC%9A%E7%94%A8%E6%88%B7%E6%8C%87%E5%8D%97.pdf) for printed results. These are numerical checkpoints. Only the first example has the separate execution trace above. The other six are numerical reconstructions. [Example 5](https://www.nec2.org/part_3/examples/ex5.html) has a second implementation using [terminal admittances](numerics.md) and a [standardized RP request](../benchmarks/networks/free/manual5.nec). Its network group is handled in a separate decoder between FR and EX. Neither special decoder expands the general single-job grammar.

The worst of the [12 impedance differences](../benchmarks/results/manual.csv) was 2.997e−4 relative. The [two example 7 scattering samples](../benchmarks/results/scattering.csv) were within 0.0015 dB. As a diagnostic, multiplying the requested frequency by `299795637.69272923/299800000` preserves the older numerical wavelength convention. It brought the worst port discrepancy to 1.97e−5. This is strong evidence that physical constants belong in a profile. It is not a fix to apply at the input because frequency also affects loads and material response.

For L. B. Cebik's [extended-kernel examples](https://antenna2.github.io/cebik/content/amod/amod81.html), the [12 selected printed values](../benchmarks/results/cebik.csv) agreed with PyNEC within 0.038 Ω. Blank printed columns indicate unsampled values. Some of the thick cases deliberately stretch the approximation. The [NBS supplement](../benchmarks/nbs/README.md) tests whether the answers resemble measured antennas and retains the beamwidth mismatch.

## What to qualify next

1. Pin original double-precision Fortran, nec2c, NEC-81 in Python and an active native derivative. Record executable hash, source revision, compiler options, physical constants, parser dialect and ground-grid provenance. Use the [outside report adapter](../experiments/reference/external.py) as an initial port screen. Add independent current, gain and ordering checks in the existing consumers.
2. Use small pairs of decks that differ in one semantic choice. Cover omitted values, negative zeros, D exponents, implicit tag zero, duplicated tags, continuations, repeated EX/LD groups, multiple jobs, rotations, mirroring and endpoint proximity. Record diagnostics and output presence as expected values.
3. Keep source and output compatibility gates independent. A numerical pass followed by a failed report read is a release failure for that advertised workflow. Publish the matrix of supported cards **and interactions**. Fail unsupported dependencies before executing them.
4. Generalize the separate network, transmission line and near-field paths. Add surfaces, full grounding, symmetry reduction and Green's function reuse with their own operator-level and public reference examples. A parser accepting their names is insufficient.
