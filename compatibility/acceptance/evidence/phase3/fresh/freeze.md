# Second public assessment registration

This is a separate test of the integrated `0.1.0.dev5` candidate. The [source audit](../../../fresh.md) selected 82 whole programs from 27 projects in 55 related design groups. Both reviewers reproduced the input lock without simulating the selection. The programs exclude earlier development and first-assessment designs. Selection was limited to public voltage-driven inputs with verified provenance, numerical serialization and native resource bounds.

Use the [registered selection](selection.json) unchanged. It requires 60 January 1981 comparisons, 82 NEC2DX comparisons and 22 historical ground tables. Count a program once, requiring all applicable profiles and every layer including output files. Failed, missing, unverified and nonfinite results remain failures. Keep exactly one attempt at each pair. No exclusions or rule changes after opening the results. Under the [integer threshold](../../../qualification.md), **all 82 must pass** to reach 99%. Keep the results separate from the 105-program assessment and all development replays. This sample is smaller than the 100-model objective and cannot certify a population pass rate.

| Object | Frozen identifier |
| --- | --- |
| Source and scorer commit | `2c5d4528f43844b10611ecc35618c2f8445ce3c8` |
| [Selection](selection.json) SHA-256 | `35ac8c78122a38a4d3f855c637bc73cda051265e7ff1b07d118741d2365da654` |
| [Input plan](plan.json) SHA-256 | `d64633e5ce9b305fa0192aa822c71040afe07adeebe80bfc43bd0cca04164844` |
| Source index SHA-256 | `b5f9f1004fd3d3e6411128ef02d03301e9891a596327bc8aef9e62516b693ec9` |
| Input audit SHA-256 | `da375cf87c30a0c5b27caa10b97cb29b82c7a01e53bbaa555a1e4547b42c6378` |
| Native ground requests SHA-256 | `7640e6ecf9844111639569d0748e799296e4c9d96d12a96dcf103472ac16075e` |
| [Base rules](../../../criteria.md) SHA-256 | `3a134ca2b7d24483cf07a930b18bb24d1d9f9b95de7d1efe1c95022ad335d66a` |
| [Report checks](../../../diagnostic-policy.md) SHA-256 | `c45963bb94c96c92b815b2e349057c10a3bd5f5509cd61dbe9e301673c6ff6ab` |
| Candidate wheel SHA-256 | `11256e8df82204babd889cd4606918f6741f955fae9ba9f293f9cec6bc020338` |
| January 1981 binary SHA-256 | `b0bb813cdd26ba93c989f028281b67eac0e2be375f51be82d1b3391fdf8b8d4c` |
| NEC2DX binary SHA-256 | `bc9e396ebc0b6c1d75ca3073d14700f12ab178bfe0ab27b95d9a571442ed79c4` |

Two checkouts built the same `nec_neo-0.1.0.dev5-py3-none-any.whl` using `SOURCE_DATE_EPOCH=1797499082`, Python 3.12.3 and setuptools 84.2.1. Use PyTorch 2.13.0+cpu and NumPy 2.5.5, one numerical thread. The six-pair rehearsal uses only synthetic controls. The local archive root is `.build/phase3-fresh-qualification`. Run the [isolated capture](../../../qualification.md#isolated-capture) once against these exact inputs, then score it offline.
