# What should an NEC-2 error mean?

**Preserve the partial report and the order of diagnostics.** A load can appear in a completed report despite matching zero segments. A fatal rejection can return process status zero. Even reversing two loads that give identical currents can change the warning stream.

The [Part III catalog](../contracts/diagnostics.tsv) numbers the 46 entries on [pp. 172–178](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=180). Use those IDs internally and retain the original wording in output. The [source review](review.tsv) maps each entry to its condition and a proposed test. The [index](index.tsv) locates **57 primary PRINT statements** in [Part II](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf). For 37 IDs the message leads to STOP, for eight execution continues and one depends on the caller. Of 13 dispositions previously marked `verify`, 12 stop. The exception is [COUPLE, CP56](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=91). ID 9 reports invalid coupling and continues through the pairs.

| Evidence for an ID | Count | Scope |
| --- | ---: | --- |
| Historical | 12 | Observed on the [GNU reconstruction](../printed/), including IDs also seen in ports |
| Ports only | 18 | Observed on [NEC2D, NEC2DX or Sun-4 NEC-81](../fortran/) including the [fixed NEC2DX reader](../lineage/) |
| Unseen | 16 | IDs 4, 6, 9, 12, 13, 14, 17, 33, 35, 38, 39, 41, 42, 43, 44 and 45 |

The counts cover [contracts](../contracts/probes.tsv), [wire joins](../joins/), [GM](../changes/), [card labels](../impedance/), [state lifetimes](../lifetimes/), [sequences](../sequences/), [limits](../limits/) and the controls below. A sighting covers one path to a message. Multiple branches, spellings and input conditions can remain untested. The index counts emissions by executable. There are 111 recorded stops and 13 continuing messages in 12 runs. One sequence supersedes the pending request twice (ID 46). Ten host I/O failures are separate. In particular, a missing input or grid does not establish ID 4. [BLCKIN](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=43) clears 777 and returns on that special EOF path. None of its direct callers in this listing supplies 777.

## Two seven-segment wires, 11 controls, two executables

[These paired results](controls.tsv) use fixed columns, identical bytes and both programs' original capacity checks. All 22 processes return zero, including early stops. The [runner](replay.py) checks echoes, diagnostic text, end card, trailer and numerical work against the expected termination path.

* **EX and LD resolve selectors differently.** On a tag with seven segments, `EX 0 1 8` stops with ID 27. `LD 4 1 8 8 10` lists a 10 Ω load but yields exactly the unloaded feed, 38.6128 + j17.9337 Ω, and the same 14 printed current rows. Using an absent tag instead stops with ID 26. [LOAD](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=235) counts tag matches before filtering by ordinal.
* **ID 28 depends on load order.** Putting 0 Ω then 10 Ω on segment 4 gives 48.6128 + j17.9337 Ω without a warning. Putting 10 Ω first gives identical impedance and printed currents with the warning. Before each addition, [LOAD](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=235) tests whether the sum of absolute real and imaginary parts already stored exceeds 10⁻²⁰.
* **Count declarations by group and profile.** The [guide, p. 175](https://lso.fe.uni-lj.si/literatura/ar/NEC/nec2prt3.pdf#page=183) gives ten excitations. Both programs parse 30 EX 0, 30 EX 5, 30 LD and 30 alternating NT/TL declarations together and reach EN. The 31st of either [EX type](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=28) stops with ID 29. A mixed 31st [network card](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=29) stops with ID 31. A 31st [LD](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=27) stops the reconstruction with ID 30. NEC2DX accepts it (`dx/nec2dx.f` lines 65 and 81 allocate 300). Both check these counts before insertion. The five capacity decks end without requesting a solve. They establish no safe limit for energized terminals.

## Backend decisions and remaining tests

1. Record each event with profile, guide ID when known, routine, phase, input position, selectors, output channel and continuation. Track job completion, partial output, truncation and numerical finiteness independently. Keep load declarations separate from the segments actually selected. Preserve order when applying them.
2. Check expanded sizes and indices **before** mutating arrays. [Network terminals](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=262) (14), [saved contacts](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=87) (17), [geometry](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=99) (33) and some patch shapes (34) can reach unsafe storage before a diagnostic. Segment normalization can precede the degeneracy test (40). Preserve a distinct preflight rejection when the historical path is unsafe. Six [wire](../historical/) and [surface corpus](../surfaces/) inputs exceeded 300 segments. Four profiles skipped [normalized sweep row 41](../limits/) because its first index is 201 in a 200-slot array, before the ID 42 warning above 50. These ten guards count as zero emissions.
3. Test unseen internal conditions with bounded units. Use synthetic partitions for 12, 13 and 43, mock integration limits for 6, 38 and 41, and directed junction walks for 39, 44 and 45. [FACTR](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=137) and [LFACTR](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=231) test **squared** pivot magnitude below 10⁻¹⁰ (ID 35). Bracket magnitude 10⁻⁵ with finite matrices. Division can precede the warning.

## Replay

The standard-library audit uses committed evidence only. `--show ID` traces a decision to the local evidence file and one-based line. `--output` writes the full index and event ledger in a fresh directory. The optional `--printed` verifies the transcription hash, primary PRINT sites and following control flow. Review row numbers address `transcription/nec.f` starting at one. `MA294@28` means Part II margin label MA294 on PDF page 28. The conditions and next checks are manual review notes.

```sh
python3 -B -S -m unittest tests.test_diagnostics
python3 -B -S -m compatibility.diagnostics --check
python3 -B -S -m compatibility.diagnostics --show 29 --output .build/diagnostic-audit
```

For the trusted native builds linked above, use fresh output directories and only the fixed generated cases.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B -S -m compatibility.diagnostics --check --printed .build/printed
python3 -B -S -m compatibility.diagnostics.replay --check --printed .build/printed \
  --control .build/lineage/build/nec2dx-bz/nec2dx-bz --output .build/diagnostic-controls
```
