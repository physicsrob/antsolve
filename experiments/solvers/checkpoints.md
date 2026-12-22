# Save and reuse a calculation

Both solvers accept `WG` to save a single-frequency system and `GF` to start a new job from it. A save can precede any excitation. It contains the structure and its factors. A subsequent drive supplies its own voltage, incident field or circuit.

Antsolve writes its own checkpoints with an `ANTSOLVE` header. The reader also accepts the earlier `NECNEOLU` header and maps the old `modern` method ID to `default` after verifying the checksum. The numerical version and solver must still match. Native NEC-2 files retain their original format.

## Restart in another call

The following example prepares an unloaded dipole at 299.8 MHz. It reads the actual file bytes in a second call and checks that the result matches a direct solve. Run it in the repository root.

```python
from antsolve import DefaultSolver, NEC2

body = """CE Dipole
GW 1 7 0 0 -.25 0 0 .25 .001
GE
FR 0 1 0 0 299.8
"""
drive = """EX 0 1 4 0 1
XQ
EN
"""
for solver, parts in ((NEC2(), 1), (NEC2(), 2), (DefaultSolver(), 1)):
    save = solver.simulate(body + "WG\nEN\n", subdivisions=parts)
    data = save.artifacts["NGF2D.NEC"]
    saved = solver.read_green(data, dialect="free")
    resume = solver.simulate(
        "CE New drive\nGF\nGE\n" + drive, green=saved, subdivisions=parts
    )
    fresh = solver.simulate(body + drive, subdivisions=parts)
    result, = resume.results
    assert result.added_unknowns == 0
    assert abs(result.impedances[0] - fresh.results[0].impedances[0]) < 1e-8
    print(solver.name, parts, saved.native, result.impedances[0])
```

In one program, follow `WG` with `NX` and a new job containing `GF`. The scheduler supplies the preceding file. [Guide 10](../../compatibility/models/free/guide10.nec) saves a radial screen and attaches a monopole in this way. The [capability audit](coverage.md) runs the entire program. Both entry points use the input dialect's file name, `NGF2D.NEC` for free fields or `fort.20` for fixed columns. Changing the report layout leaves that choice alone.

## Which file belongs to which solver?

| Calculation | File contents | Reader |
| --- | --- | --- |
| NEC-2, original wire cuts | [Native NEC-2 NGF](../../docs/ngf.md) | `antsolve.compat.read_green` or `NEC2().read_green` |
| NEC-2, refined cuts | Collocation checkpoint, including subdivisions | `NEC2().read_green` with the saved cuts on continuation |
| Antsolve with wires, `GN 2` and no explicit `KH` | Version 5, with paired radius samples | `antsolve.read_green` or `DefaultSolver().read_green` |
| Other Antsolve jobs | Version 4 | `antsolve.read_green` or `DefaultSolver().read_green` |

Use the same solver to write and read a checkpoint. It rejects another solver's factors. The continuation checks the subdivisions of every retained interval before preparing an operator. A native file requires the original cuts. Keep separate files when comparing methods. A checkpoint retains the dialect's file name for the benefit of the job schedule, and its listing identifies it as a solver checkpoint. Only the native row is interchangeable with the historical programs.

**Rerun `WG` for version 4 Sommerfeld wire saves without an explicit `KH`.**
The [wire equation](../../docs/ground.md#default-wire-reactions) changed.
The dimensions alone cannot tell the two operators apart. A version 4
save remains usable for free space, perfect ground, `GN 0`, a patch-only
system or an explicit `KH`. If a turn at exactly 45° now produces a
different internal mesh, the reader also asks for a fresh `WG`.

**Regenerate every Galerkin preview save with `WG`.** Versions 1–3, including `galerkin_edges`, describe an earlier operator. The [reader](../../antsolve/solvers/checkpoint.py) rejects those files even with a valid checksum. The Antsolve checkpoint records the requested subdivisions. The loader reconstructs the additional knots, validates the dimensions and restores the factors. Native NEC-2 and refined NEC-2 version 1 files retain their original formats.

The header precedes JSON metadata for the method, frequency, numerical controls, ground, connectivity, sampling, patches and load laws. Optional ground table bytes precede the little-endian integer pivots and complex128 LU factors. The reader checks lengths, integrity with SHA-256, metadata, matrix dimensions, pivots and finite entries. Treat inputs as trusted local data. The digest detects accidental damage. It does not identify an author. A change in the numerical operator requires a new format version.

## What gets reused?

* A matching system and a new drive need only the saved factors. Repeated saves on a single preparation share one file. Checkout saves can share the live LU. Reading bytes always produces independently owned factors. Native saves require the assembled operator, so the scheduler retains it only for a preparation that will write one.
* A stream retains a discarded file across jobs only if another `GF` will consume it. An active preparation or a caller can still own the file. A collected `Run` keeps every save, and its final file map reuses the last save's immutable bytes.
* A changed wire connection, new patch or added conductor can change old equations as well as add new ones. The [extension calculation](extension.md) assembles the changed system and factors a Schur complement when reuse is valid. Changing the common wire-to-patch grid can require a full factorization. A suppressed face keeps its original identifier and reports zero current.
* A method-specific checkpoint inherits `EK` and `KH` independently. An explicit card overrides just that setting. Changing the kernel on saved wires requires a fresh factorization. A patch-only operator survives a change to the kernel for new wires. Use `EK -1` when a new contact requires the ordinary wire kernel. Native NGF keeps the [original restart rules](../../docs/ngf.md#restart-behavior).
* Repeat the intended `GE` setting in the new job. The interpreter preserves the historical limitations on changes to frequency and ground, subsequent saves within the same `GF` job and discontinuity sources after a restart.

The [file tests](../../tests/test_solver_checkpoints.py) check separate calls and consecutive jobs, streaming, incompatible methods and meshes, independent control overrides, warning counts, loaded networks and corrupted files. The [matrix tests](../../tests/test_solver_extension.py) compare changed systems to fresh calculations, including multiple complex drives, moving a joint and joining a wire to a surface.

```sh
python -m unittest tests.test_solver_checkpoints tests.test_solver_checkpoint_identity \
    tests.test_solver_schedule tests.test_solver_extension
```
