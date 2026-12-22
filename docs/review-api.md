# Public API and package review

**Keep the NEC program as the unit of work.** The six functions in [`antsolve`](../antsolve/__init__.py) give callers three useful paths. A second general model builder would need its own rules for job order, deferred observations, saved systems and matrix reuse. Keep those rules in the [interpreter](../antsolve/program.py).

| Caller | Entry point | Contract to preserve |
| --- | --- | --- |
| Analyze a deck or produce a report | `simulate(data)` | `Run.actions` retains the schedule. `results` selects solves and observations. `saves` selects factorizations. Reports and files are lazy. |
| Process a sweep or restart | `parse_program(data)` and `execute(program)` | Consume actions in order. Use `read_green(bytes)` or `read_grid(path)` for explicitly supplied files. Earlier actions can succeed before a later failure. |
| Differentiate a wire design | `wire_plan(program, index=i)` | Select a zero-based execution. The resolved event carries the drive, medium and integration cutoff. Keep unsupported calculations on the full program path. |

Treat the exported records as descriptions of inputs and results. Favor named attributes over positional construction. An execution index counts actions, including saves. A frequency can occur more than once. This checkout example identifies the save in memory and prints the restart impedance of about 93.274 + j18.995 Ω. It writes no files.

```python
from pathlib import Path
from antsolve import GreenResult, execute, parse_program

program = parse_program(Path("compatibility/models/free/guide10.nec").read_bytes())
for action in execute(program):
    if isinstance(action, GreenResult):
        print("Saved system", action.execution.job)
    else:
        print(action.frequency_mhz, action.impedances)
```

## What the review changed

**Isolate CPU allocations from the caller's PyTorch device.** In the frozen `dev6` wheel an ordinary dipole ran inside `with torch.device("meta")`, but the [lossy-ground dipole](../benchmarks/models/horizontal_g2.nec) failed during grid generation. Some [saved-system allocations](../antsolve/ngf/factors.py) also inherited the caller's device. The [generator](../antsolve/kernels/somnec/generator.py), [grid reader](../antsolve/kernels/somnec/table.py) and factor routines now allocate explicitly. A device context spanning a generator yield could leak into the caller's own work.

The [regression](../tests/test_green_jobs.py) saves and reloads a two-cell structure over Sommerfeld ground. It checks serialized bytes, restored matrix, currents and the caller's device between yields. A separate check on the updated source reproduced the ordinary CPU feed impedances under a meta default device, inference mode and CPU autocast for a dipole, a wire restart, the lossy-ground dipole and guide 10. The meta device detects unintentional allocation without requiring an accelerator. These tests cover CPU execution only.

## What a consumer can rely on

The first review installed the [pinned wheel](../compatibility/acceptance/evidence/phase3/dev6/spot/freeze.md) into an isolated Python 3.12.3 environment with NumPy 2.5.5 and CPU PyTorch 2.13.0. The checkout, PyNEC and SciPy were absent from the import path. Collected and streamed currents and fields matched exactly for the dipole in [free](../benchmarks/models/half.nec) and [fixed](../benchmarks/fixed/half.nec) formats, [guide 10](../compatibility/models/free/guide10.nec) and the [FUNET array](../compatibility/models/free/funet-ra10.nec). The installed command produced the same reports after removing timing lines. The saved system and plot file matched byte for byte.

**Decide when a job is complete.** If the application promises a listing and side files, request both `run.listing` and `run.artifacts` before acknowledging success. A synthetic free-field wire with tag 123456 solved, then exceeded the wire specification's print width. The [file adapter](../antsolve/files.py) exited 1 and published nothing. Preserve lazy output for callers that need only measurements.

## Package boundary

Keep the [package allowlist](../pyproject.toml), [dependency checks](../tests/test_architecture.py) and [wheel test](../tests/check_wheel.py). The wheel contains 57 Python modules and no research inputs. Moving directories would disrupt historical evidence paths with little benefit here.

The dev6 long description embedded the [checkout guide](backend.md). Four of five examples depended on local decks and 27 links pointed to checkout resources. The dev7 wheel uses a [standalone dipole](package.md). The wheel test reads and runs the exact example from package metadata. An independent installation in an empty directory also returned 84.8163 + j48.0086 Ω and 2.18 dBi with no checkout on the import path.
