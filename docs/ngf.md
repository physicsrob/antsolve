# Numerical Green files

This page covers the **native NEC-2 files** produced by `--compat` on
the original cuts. For the default solver use [Antsolve checkpoints](solver-interface.md#saved-calculations)
and `antsolve.read_green`.

A `WG` job saves the factored structure at one frequency. A `GF` job
can change the drive or add to the structure. Pass the file across
`NX` in one program or [restart in a separate call](backend.md#saved-systems-and-external-outputs).
The [phased array example](../examples/restart_array.py) saves two
dipoles once per solver and reuses each save with two drive phases.

For fixed-column decks, use `dialect="fixed-bz"` on both calls to
`antsolve.compat.simulate`. With the imports in the restart example, use
`saved = read_green(writer.artifacts["fort.20"])` and pass `green=saved`
to the second call. The reader detects the dialect from the first record.
Keep the artifacts and listing from the same run.
`saved.to_bytes()` returns the exact input, including inactive padding.

## File boundaries

[The codec](../antsolve/ngf/codec.py) targets the two pinned little-endian GNU
builds. Each sequential record has four-byte length markers at both ends.
Reals have eight bytes and complex values have sixteen bytes.

| Input dialect | Host | Saved name | Integer bytes | Header bytes | Title fields |
| --- | --- | --- | ---: | ---: | --- |
| `fixed-bz` | January 1981 | `fort.20` | 8 | 128 | 13 A6 |
| `free` | NEC2DX | `NGF2D.NEC` | 4 | 88 | 19 A4 |

Both hosts use eight-byte slots for each title word. Up to five lines are
active. Longer comment streams retain the first four and the last. The file
also carries the frequency, wavelength, symmetry and cell dimensions, ground
parameters, optional radial screen, optional GN 2 [Sommerfeld grid](somnec.md#table-lifetime),
and the storage partition. The decoder caps the number of unknowns at 4096.
The 1981 build also limits the sum of wires' segment counts and patches to 300.
Other compilers, endianness and precision conventions need separate evidence.

[Geometry records](../antsolve/ngf/geometry.py) carry normalized wire centers,
lengths and radii, unit directions, signed connections and tags. Patch slots
run in reverse order. `saved.geometry` preserves read-only normalized wire
data. `saved.segments` holds the endpoints in metres used by `GF 1`.
`saved.model` reconciles round-off at joined ends and verifies each signed
connection. A positive self connection identifies a ground image. The original
`GE` flag, `EK`, `KH`, feeds and load declarations cannot be recovered from the
file. `saved.loading` contains the active load in ohms per normalized length
on each segment when a load record exists. The embedded ground grid and
reconstructed operator are returned as private copies.

## Restart behavior

Use `GF` as the first geometry card. Keep the solver, input dialect and
cuts fixed. Include a calculation after `GE` and leave out `FR`, `GN`
and `WG`. The saved block retains its frequency, ground and loads.
New [`LD` cards](cards.md#loads) can only load added wire segments.

Repeat `GE 1` on the `GF` job to retain a grounded wire end. Both historical
programs run CONECT on the combined geometry. Plain `GE` or `GE -1` opens
that end even though the saved factors still describe the grounded system.
For a nine-segment monopole at 299.8 MHz, the same saved file over
perfect ground gives 41.949 + j24.455 Ω
with `GE 1` and 75.5171 + j44.3274 Ω with plain `GE`. These measurements
describe the historical convention. For a deliberately changed ground
contact, rebuild the structure before saving.

When a continuation adds no unknowns, NEC2DX skips the matrix timing
section and retains the last matrix fill's `KH` and `EK` values for the
electric near field. An independent run starts with both values zero.
The 1981 program prints matrix timing and uses the current controls.
An extension also uses the current controls. The backend keeps this
state within one `execute` or `simulate` call. The input dialect determines
which near-field convention applies. Changing the report layout affects
presentation, including the timing section.

A restart can differ numerically from building the whole antenna at once.
For example, attach four branches at an interior junction of a saved
ten-segment mast over soil at 299.8 MHz. Both historical programs report
12.0268 − j336.957 Ω either way with the ordinary kernel. With `EK` on both
jobs they give 11.9338 − j333.675 Ω after restart and 11.9940 − j333.819 Ω
on a fresh assembly.

The backend rejects `EX 5` following `GF` for either file lifetime. A
fresh NEC2DX process and a continuation of the writer can disagree by
orders of magnitude on the same saved dipole. The
[research log](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/log.md#saved-systems-and-the-discontinuity-source)
records the controls for investigating that difference.

## From native factors to a solve

[The factor reader](../antsolve/ngf/factors.py) distinguishes the five storage cases.

| Case | Layout | Factored quantity |
| --- | --- | --- |
| 1 | Full in-core matrix | Physical operator |
| 2 | Interleaved in-core modes | Each modal operator |
| 3 | Forward and reverse disk blocks | Plain transpose of the operator |
| 4 | One full record per mode | Each modal operator |
| 5 | Forward and reverse disk blocks per mode | Plain transpose of each modal operator |

The in-core elimination swaps trailing rows and leaves earlier multipliers
in their old order. NEC2DX also transposes the in-core payload relative
to the 1981 build. Disk factors already carry the reordered lower triangle
and a final permutation. The reader converts each mode once into the pivot
and triangle conventions used by `torch.linalg.lu_solve`. The serialization
reproduces FBLOCK, FACTR and LUNSCR record conventions in memory.

`saved.solve(rhs)` accepts one vector or several columns in physical order,
with all wire rows before the tangential patch pairs. It groups rows by
cell, transforms the drives, solves each mode, and returns the currents in
the original order. The first row and column of the rotational transform
are implicit ones. The small phase round-off in FBLOCK makes that transform
only approximately unitary. `saved.matrix()` uses its explicit inverse when
recovering the equivalent operator for checks.

A solve can differentiate with respect to its drive. Serialization freezes
the original structure and carries no geometry gradient through the file.
[The extension solver](../antsolve/kernels/extension.py) applies the saved
factors to the added coupling columns and drives. It retains the old block
when enforcing replacement conditions at changed contacts.
