# Phase 3 blind registration

Recorded before opening the reserved simulations. This directory preserves the initial decision even if a later development build resolves a failure.

* The [selection](selection.json) contains 105 public programs across 52 families, 81 applicable fixed decks and 105 applicable free decks. There are 186 required pairs and 33 native ground tables. See the [source plan](../../../catalog.md) and [aggregate lock](plan.json).
* Each selected model earns one vote. All its applicable readers must pass behavior, numerical and layout checks with matching file effects on the same attempt. Any failed or unverified result counts against the full denominator. At least 104 models must pass to reach 99%. No selection changes, tolerance changes or reruns. Report by source, family and feature. Personal models are ineligible.
* Use the [qualification process](../../../qualification.md) at the source revision below. The scorer, reference builds and candidate are frozen together. A fresh checkout was built twice with the same result. The controlled six-pair rehearsal generated ground tables independently. It did not execute a selected model.

| Object | Frozen identifier |
| --- | --- |
| Source and scorer commit | `7a55c3a8931c4e0352e45fb8d62de510c3ed3b35` |
| Registered selection SHA-256 | `d34a84f9ba748333f032fe1366671b47edfe5ef6819741c12f552384044d5e88` |
| Combined input plan SHA-256 | `dbea0ca55910ae83dfb5296d30a29d3917c36ca77ac23de21e46ff6246e53ea6` |
| Input audit SHA-256 | `9e357c71eff0803f53aac03ae5cfe0b1c0a8268c513de4c7608bda79a5cb11dd` |
| Native ground requests SHA-256 | `4a26073d57d8f0afcddfc3c8e9d86377be267398e0abd8023cd9257fbb240c5b` |
| Criteria SHA-256 | `3a134ca2b7d24483cf07a930b18bb24d1d9f9b95de7d1efe1c95022ad335d66a` |
| Wheel SHA-256 | `34dc047db728b6af828e7fac9ca242329888063e5e1f3608673c0a87e0b3a387` |
| January 1981 binary SHA-256 | `b0bb813cdd26ba93c989f028281b67eac0e2be375f51be82d1b3391fdf8b8d4c` |
| NEC2DX binary SHA-256 | `bc9e396ebc0b6c1d75ca3073d14700f12ab178bfe0ab27b95d9a571442ed79c4` |

Build with `SOURCE_DATE_EPOCH=1797495285`, Python 3.12.3 and setuptools 84.2.1. The wheel is `nec_neo-0.1.0.dev3-py3-none-any.whl`. The isolated package runs with PyTorch 2.13.0+cpu and NumPy 2.5.5. The local archive root is `.build/phase3-qualification`. This registration governs the first attempt only.
