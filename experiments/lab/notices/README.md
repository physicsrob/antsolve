# What is in the release archives?

The [owner review](../../../research/release/README.md) covers the remaining decisions. This directory records a file and wording comparison of the archived `0e0ff92` build of NEC-Neo 0.1.0rc2. It does not redistribute upstream source files or model collections.

| Record | What it establishes |
| --- | --- |
| [inventory.json](inventory.json) | Archive digests, dependency and license fields, member counts and comparison with Git |
| [files.tsv](files.tsv) | Every regular member, size, archive membership and SHA-256, with the source archive's root directory removed |
| [fixture.json](fixture.json) | The later `0927cc7` build checked against `af2418a`. The two commits have identical distribution inputs |
| [pins.tsv](pins.tsv) | Exact external sources used here, including two Git revisions and the Linux x86-64 PyNEC distribution |
| [review.tsv](review.tsv) | Starting lines of shared wording in the wheel and locations for manual review |
| [history.tsv](history.tsv) | Selected packaged passages, their earlier Git versions and direct comparison locations |

All 152 runtime files agree byte for byte. In the source archive the ten decks are two forms of `half.nec`, one vertical, two three-element Yagis and five 14-element Yagis. The subsequent `b09e836` checkout differs at four shipped paths, `README.md`, `docs/how-it-works.md`, `docs/figures/how-it-works.svg` and `docs/research-index.md`. The archive hashes apply only to the recorded build.

## Check a new candidate

Run this from the full checkout of the candidate after `make check-release`.
Pass the directory containing one wheel, the matching source archive and
their checksum file. Keep the output with that build.

```sh
python -S -m experiments.lab.notices.inventory dist .build/inventory --check --revision HEAD
```

This compares all shipped project files with both the working sources and
the given Git revision. It catches tracked modules, guides, Python examples
and conventional notices deleted locally before packaging, even if both
archives omit them. The generated metadata is checked against the
release contract, including the exact [license expression and notice
files](../../../tests/release_terms.py). The source archive also carries [citation metadata](../../../CITATION.cff).
The checks establish which bytes and declarations ship. The [owner
review](../../../research/release/README.md) addresses third-party rights.
The historical replay has a [separate cross-check](../release/README.md).
Omitting `--check` keeps the original archive-only inspection mode below.

## What matched

The search lowercases each file, removes numeric Hollerith prefixes attached to letters, then takes runs of six ASCII words of at least two letters each, spanning at most three lines. A run needs 30 characters counting the five spaces. Each row groups matches by wheel file and first line. This is a way to locate shared wording. An absent match offers no assurance about translated code, algorithms or provenance.

The 42 locations comprise 41 report headings, labels or diagnostics and one technical docstring in [electric.py](../../../antsolve/kernels/electric.py#L67). Several matches appear only in the C++ column of the search because historical format statements split words across records or use repeated fields. These are the manually checked counterparts in the raw [1981 transcription](../../../compatibility/printed/build.json), before host changes.

| Wheel location in `antsolve/` | `nec.f` lines | Content |
| --- | --- | --- |
| `kernels/electric.py` 67 | 2546–2547 | Three current terms, described in a different order |
| `listing/fields.py` 19–20, 91 | 6741–6745, 5963–5968 | Pattern units and near-field column labels |
| `listing/geometry.py` 235–237 | 2509–2515 | Segment numbering, radius and orientation |
| `listing/solution.py` 31, 98 | 2214–2217, 5903–5904 | Isolation and network headers |
| `listing/structure.py` 21–23, 30–32 | 5205–5222 | The six load labels |

One useful exception is `listing/geometry.py` line 49. The helix report is present at `nec2dx.f` line 2552 and [`nec2dxs.f` line 3226](https://github.com/yeti01/nec2/blob/b91085ea98bdaf1fbdc43a7c97f0d0fcc2225396/nec2dxs.f#L3226-L3228). The 1981 dialect lacks [GH](../../../docs/wire-shapes.md).

For a separate check on the numerical lineage, the [ground cutoff](../../../antsolve/kernels/ground.py#L262) at squared range 0.95 occurs in `nec.f` line 2726 and [NEC2++](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/src/nec_context.cpp#L3005). The [short-segment threshold](../../../antsolve/kernels/wire.py#L299) of 0.015 occurs in `nec.f` lines 7138 and 7651 and [NEC2++](https://github.com/tmolteno/necpp/blob/507341f6624b85aae79e3abc978d0f9ff32ddc60/src/c_geometry.cpp#L2822). Neither number identifies which source was consulted.

## Reproduce without running a solver

Run from the full repository. Point `candidate` to a directory with one trusted Antsolve wheel and matching source archive, and `printed` to the [transcribed files](../../../compatibility/printed/README.md#rebuild-and-check). Use the Git revision that produced the files. The example assumes the current commit.

```sh
here=experiments/lab/notices
out=.build/notices
python "$here/inventory.py" "$candidate" "$out" --revision HEAD
```

To reproduce the comparison, keep each [pinned input](pins.tsv) under its listed name in a private cache. These commands fetch the files if needed. The scripts read bytes directly and do not install or import either distribution.

```sh
src=.build/notice-sources
mkdir -p "$src"
tail -n +2 "$here/pins.tsv" | while read -r sha name url
do
    test -f "$src/$name" || curl --fail --location --proto '=https' "$url" --output "$src/$name"
done
python "$here/source_check.py" "$candidate" "$src" "$out" --printed "$printed"
```

Compare `$out/review.tsv` with [the archived wording review](review.tsv). The Antsolve rename changed the package directory from `necneo/` to `antsolve/`. The report heading added one line in `writer.py`, moving the passage at line 154 to 155. The 42 matching locations in the reference sources stayed the same.

To reproduce the old inventory and wording files byte for byte, run the tools from checkout `05eb988` against the archived NEC-Neo pair built at `0e0ff92`. Pass `--revision 0e0ff92` to the inventory command. Keep the original filenames when checking the recorded hashes.

The checker verifies hashes before reading upstream members. It checks the PyNEC native module against [the benchmark fingerprint](../../../benchmarks/environment.json) and compares the four C++ source files and the license text across the respective archives. Omit `--printed` for a partial comparison without the transcription. In that case the last diff will differ.

## Review the code history

Use a checkout with Git history back to `64a86ea`. With `candidate`,
`src`, `printed` and `out` as above, run

```sh
python -S -m experiments.lab.notices.source_check "$candidate" "$src" "$out" --printed "$printed" --history
```

The [manual review](../../../research/release/history.md) selected
25 locations using one-based inclusive lines. The script checks the
packaged slices against `af2418a`, then records 128 passage hashes
in `history-check.tsv`. The `identical` and `changed` labels compare a
selected **earlier project passage** with its counterpart in the wheel.
The `comparison` rows locate original listings, ports and earlier local
experiments. Each input keeps its original line endings. Only hashes
and locations go into the output. If a range moves or changes,
inspect it again and record any revisions to the map. Files outside the
selected ranges still need review.
