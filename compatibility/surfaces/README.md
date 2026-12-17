# Extending the 1981 comparison to patch models

**34 of the 39 [public files](../models/README.md) now have paired historical and fixed-column NEC2DX results. All 23,547 printed total-gain samples agree.** The programs disagree on some small components, and the result can depend on the preceding frequency. Keep the original sweep and matrix capacity when recording a reference.

The [index](index.tsv) counts each file once. The two executables received identical fixed-column inputs in each pair. This measures agreement between related GNU Fortran builds at displayed precision. The [1981 reconstruction](../printed/) comes from the printed listing. Physical accuracy, arbitrary NEC input and the replacement solver remain separate questions.

| Evidence | Files | Jobs | Total-gain rows | Differing total gains |
| --- | ---: | ---: | ---: | ---: |
| [Guide tables](../paper_tables/diagnose.py) | 6 | 11 | 310 | 0 |
| [Prior public wires](../historical/results.csv) | 15 | 15 | 10,879 | 0 |
| [Additional public inputs](comparisons.tsv) | 13 | 13 | 12,358 | 0 |
| Excluded before execution | 5 | 5 | — | — |

The first two rows reference committed evidence. The guide comparison counts the two programs’ complete paired tables, including fields illegible in the paper scan. The [13 changes](../paper_tables/evidence/storage.tsv) are relative to NEC2DX. The wire study uses its own decoded field set. Keep the studies’ field counts separate. A direction is a printed row and can recur at multiple frequencies or incidence angles.

Four FUNET files contain `PL`, absent from the [1981 control list, MA58–59](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=25). These are auerbach, ra10, ra20 and ra20x4. The last has 552 segments. Tonna has 361. Both exceed the 300 geometry slots. Their index hashes identify the proposed I3 bytes. The replay neither runs these five nor removes cards or reduces segmentation.

## What differed

The 13 additional cases comprise the ten University of Delaware patch examples, Pinion TEST299, the FUNET crossed-line log-periodic array and a finite-range quad. The patch cases include three surface-only designs, seven mixed geometries, linear and circular plane waves, two simultaneous voltage drives and an 81-point near-field grid. Across **166,549 displayed fields** there are **1,936 unequal values**, plus 55 signed-zero changes. The [field breakdown](by_field.tsv) keeps raw angle differences, including wraparound.

* Every field agrees in 16 feed rows, 18 network-terminal rows and 1,044 wire-current rows. The near-ground row on TEST299 and all three quad range factors also agree.
* The 509 patch-current rows have 116 differing values. The largest difference in a printed tangential magnitude is 10⁻¹⁵. All 18 near-field differences are Ey magnitudes and phases. The largest changed Ey magnitude is 1.1956 × 10⁻¹⁶ V/m.
* The 1,800 pattern differences comprise 1,798 field magnitudes or phases, one tilt of +90° versus −90° on patch05, and a first-component gain of −182.08 versus −182.09 dB on patch09. The largest absolute difference in printed field magnitude is 2 × 10⁻¹⁴. Raw phase changes near a null can be large.
* The other two differences are LPDA network losses. The largest difference is 1.38778 × 10⁻¹⁷ W. Both builds also change this residual at 16 MHz when run separately. The eight crossed lines use zero length inputs, so the code derives lengths from geometry. These observations alone cannot isolate a unique cause.

## Two controls

**Storage.** The historical program keeps its original 4,000 complex matrix entries. In [comparisons.tsv](comparisons.tsv), `blocks` gives the block count, width and final used columns. TEST299 used 50 blocks of six with five in the last. The diagnostic `nec-in-core` changes only the allocation to 90,000 complex entries. Five primary listing bodies match NEC2DX and eleven match in this diagnostic, after the [historical comparison](../historical/replay.py) removes banner, timing and storage differences and right-trims lines.

**Sweep state.** The [eight single-frequency controls](sweeps.tsv) replace only `FR` and start a fresh process per frequency and program. They do not enter the public case counts. In-core NEC and NEC2DX agree on every compared token in every fresh run. Their original [patch10](../models/free/udel-patch10.nec) sweep disagrees in 849 pattern tokens, including 21 signs on zero.

| MHz | Original NEC vs DX | In-core NEC vs DX | Fresh in-core NEC vs fresh DX | DX sweep vs fresh DX |
| ---: | ---: | ---: | ---: | ---: |
| 250 | 394 | 0 | 0 | 0 |
| 300 | 492 | 447 | 0 | 0 |
| 350 | 439 | 402 | 0 | 0 |

Each entry counts unequal displayed tokens. [MAIN MA466–493](https://www.nic.funet.fi/pub/ham/antenna/NEC/nec2prt2.pdf#page=31) scales the current geometry by the ratio of new to previous frequency, squaring the ratio for patch areas. The [restored NEC2DX](../lineage/) source `nec2dx.f` lines 554–611 saves the original geometry and scales from it at every step. All three patch10 frequencies and the 50 MHz increment are exactly representable in binary. The comparison isolates a sweep-history effect and identifies a plausible arithmetic path. It leaves both sources unchanged.

## Reproduction

Use trusted [printed](../printed/), [native](../fortran/) and [fixed reader](../lineage/) builds, Python with NumPy and a fresh output directory. The offline tests start no native executables.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m unittest tests.test_surfaces
python3 -m compatibility.surfaces.replay --printed .build/printed \
  --build .build/reference \
  --control .build/lineage/build/nec2dx-bz/nec2dx-bz \
  --output .build/surfaces --check
```

[Preflight](catalog.py) checks the pinned model inventory and free-deck hashes, verifies ordered numeric records after I3 serialization, and compares predicted geometry and table counts to the earlier free-field runs. The [guards](__init__.py) are specific to the reviewed fixtures. They check N+M geometry, N+2M equations, N+3M currents, matrix capacity, surface separation, tagged source and line indices, network limits including [VSRC](../lifetimes/), and unnormalized requests. The LPDA’s 1,369-point pattern streams with normalization off. Do not pass arbitrary decks to the legacy executables.

The replay checks four matrix units, record boundaries, frequency and card order, termination, source and terminal identities, and complete [ordered tables](listing.py). It writes raw runs and a local `ledger.tsv` of token changes. `ordinal` counts rows within each frequency, with network, power and range entries appended after the guide-style tables. `--check` compares all five committed TSVs, including [listing fingerprints](fingerprints.tsv) excluding only timing records. The earlier 21 files can be rerun with the [wire](../historical/) and [guide](../paper_tables/) instructions.
