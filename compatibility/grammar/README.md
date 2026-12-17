# How five native NEC-2 readers interpret the same characters

**Choose the input dialect before splitting a card into fields.** On one seven-segment dipole, an excitation containing `1 2` meant 1 + j2 V, 0.012 V or 0.102 V depending on the reader. Source spelling and field boundaries need to survive parsing.

These are [160 native runs](results.tsv), all using the [same wire](../../benchmarks/guide/example1_free.nec) with a nonzero tag, center feed and one `XQ`. [The generator](__init__.py) varies one excitation card, geometry field or label at a time. No candidate implementation is involved. The [archived Fortran builds](../fortran/build.json) provide NEC2DX, NEC2D and Sun-4 NEC-81. The [fixed readers](../lineage/evidence/build.json) are diagnostic builds of NEC2DX using I3 geometry tags and either GNU's default blank handling or explicit blank-as-zero (`BZ`). Sun-4 uses I4 geometry tags. All fixed control cards here use I3 and E10.3 for the real fields.

| Program | Cases | Complete | Stopped with exit 0 | Stopped with exit 2 |
| --- | ---: | ---: | ---: | ---: |
| NEC2DX free | 35 | 31 | 4 | 0 |
| NEC2D free | 35 | 31 | 4 | 0 |
| NEC2DX I3 | 30 | 25 | 2 | 3 |
| NEC2DX I3 BZ | 30 | 25 | 2 | 3 |
| Sun-4 fixed | 30 | 24 | 3 | 3 |

The 31 completed free cases produced identical listings across the two ports after dropping timing lines. The failure counts include deliberate negative tests. All inputs have explicit `EN`. Completion requires status zero, the expected wire, an `EX XQ EN` echo sequence, one observed feed on segment 4 and a runtime trailer. The [replay](replay.py) verifies completion separately from the process status. It keeps the echoed F1 and F2 separate from the applied complex drive. For example, both a missing drive and `0.` echo zero but apply 1 V.

## Observed voltage in volts

Strings in the first column follow the four integer fields of `EX`. The fixed variants right-align each test string in the ten columns of F1. The symbol ␣ indicates one space.

| Characters | Free | I3 and Sun-4 | I3 BZ |
| --- | ---: | ---: | ---: |
| `12.` | 12 | 12 | 12 |
| `12` | 12 | 0.012 | 0.012 |
| `12E-1` | 1.2 | 0.0012 | 0.0012 |
| `12D-1` or `12-1` | real field error | 0.0012 | 0.0012 |
| `12.E-1`, `12.D-1` or `12.-1` | 1.2 | 1.2 | 1.2 |
| `1␣2` | 1 + j2 | 0.012 | 0.102 |
| `1␣2.` | 1 + j2 | 12 | 102 |
| `12␣` | 12 | 0.012 | 0.12 |
| `12.,3.` | 12 + j3 | 12 + j3 | 12 + j3 |
| `12.!hi` or `12.␣!hi` | 12 | floating read error | floating read error |

- The free readers accept the first integer immediately after the card label and collapse leading, repeated and trailing commas. `EX 0,0,4,0,,12.` therefore applies 12 V. The integer `4.` selects segment 4. The spelling `4.0` stops both programs. The free scanner uppercases the record, splits on spaces and commas and stops at `!`. If a real field has no point, it inserts one before `E` or appends one at the end. See `PARSIT` in the [prepared sources](../fortran/README.md), lines 7488–7638 of `dx/nec2dx.f` and 7503–7653 of `nec2d.f`.
- A single tab between `12.` and `3.` yielded just 12 V in both free readers. A general whitespace split would give 12 + j3 V. Treat this as a GNU runtime observation and flag tabs when exact interpretation is unavailable.
- A comma inside fixed F1 ended the field early. In the `with_comma` case, both components fit into the ten columns ordinarily used for F1 alone. This behavior and the implicit decimal in `12E-1` are specific to the tested formatted reads. The geometry radius field `100` in F10.5 read as 0.001 m. Tag digits `1␣2` became tag 12 with default blanks or 102 under BZ.
- Lowercase `ex` and `gw` succeed in both free readers. The three fixed readers stop with exit zero. All three echo the lowercase `ex` and its numeric fields before reporting a bad label. Lowercase `ce` succeeds on both free and both restored readers. Sun-4 stops at the comment card.
- The 15 early stops with status zero require checking more than the return code. In the four free-field errors, NEC2DX writes the position of the bad field to the listing and NEC2D writes it to stdout. Both write `STOP CARD ERROR` to stderr. Fixed numeric read failures exit 2 and report the floating read error on stderr. These distinctions are observable to batch callers.

## Comment labels in the 1981 listing

**The `fixed-bz` parser accepts some inputs that stop the [1981 reconstruction](../printed/README.md).** A [separate check](printed.tsv) replays the 30 NEC2DX I3 BZ inputs on both executables. The reconstruction completes 24. NEC2DX BZ completes 25 and reproduces all 30 archived observations. The sole difference in the recorded parsing outcomes is `lower_CE`. Replace just the first line of the successful `point` deck with `ce`. NEC2DX BZ drives segment 4 with 12 V. The reconstruction reports a comment label error and exits with status zero, before any geometry, feed, EN echo or runtime trailer. Both programs stop with status zero on lowercase geometry and excitation labels and status two on the three malformed numeric fields.

Six further [controls](printed.py) cover the rest of the case combinations. For each label, the four spellings differ only in the first two bytes. The CM controls carry the same mixed-case title and an uppercase CE.

| First label | 1981 reconstruction | NEC2DX BZ | Candidate parser with `fixed-bz` |
| --- | --- | --- | --- |
| `CE`, `CM` | 12 V | 12 V | 12 V |
| `ce`, `cE`, `Ce` | Comment label error | 12 V | 12 V |
| `cm`, `cM`, `Cm` | Comment label error | 12 V | 12 V |

[MAIN MA72–81](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25) prints the payload and compares the two input characters directly. The [restored NEC2DX source](../lineage/README.md) calls `UPCASE` at line 141 before comparing the labels. The [candidate parser](../program.py) follows that later convention. Selecting the `nec1981` output layout leaves this input discrepancy in place. Preserve the original card bytes and track comment case separately from numeric blank editing and output width.

The 36 trials per program include deliberate errors. Across those trials the [parser tests](../../tests/test_grammar_printed.py) verify 25 matching successes, five common rejections and six extra candidate acceptances against the reconstruction. They compare the selected feed, applied voltage and echoed excitation fields without running a candidate solve. These 72 native runs, including the 30 repeated NEC2DX BZ controls, are separate from the original five-reader counts. In [printed.tsv](printed.tsv), `report` denotes the listing on stdout for the reconstruction or the output file for NEC2DX BZ.

## Offline checks and replay

Use Python 3.10 or newer from the repository root. Run the [Fortran build](../fortran/README.md) and [fixed reader replay](../lineage/README.md) first to populate the two build directories. The unit tests use the saved table alone.

```sh
python3 -m unittest tests.test_grammar
python3 -m compatibility.grammar.replay --build .build/reference \
    --lineage .build/lineage --output .build/grammar --check
```

Choose a fresh output directory. The command reads only the generated fixtures. It verifies both parent manifests and all five binary hashes before running a process in a separate directory for each input with a five-second timeout. `--check` also requires the archived manifests and exact TSV bytes. For a different compiler omit that flag and inspect the results separately. `results.tsv` has one row per input and profile, with status, primary diagnostic and channel, stop message flag, EN and trailer flags, echo, tag, applied voltage and input and untimed listing hashes. A dash marks an absent observation. Raw files and the local executable digests stay in the output directory.

For the historical check, first [build the reconstruction](../printed/README.md#rebuild-and-check). The [runner](printed.py) verifies the complete generated input set and both executable digests before launching the programs. Use a fresh output directory. The native replay requires only the Python standard library. The parser tests additionally use NumPy.

```sh
.venv/bin/python -m unittest tests.test_grammar_printed
python3 -B -S -m compatibility.grammar.printed --printed .build/printed \
    --control .build/lineage/build/nec2dx-bz/nec2dx-bz --output .build/printed-grammar --check
```
