# Screening public programs before qualification

The [registration tool](reserve.py) reads the previously reserved Ubuntu xnec2c package. It verifies the package, archived NEC and CSV members, inventory, source metadata and two historical executables. It only reads and converts inputs. It does not start an antenna solver, run a program from the archive, or use simulator results to select cases.

| Review | Count |
| --- | ---: |
| Source programs | 75 |
| Source families | 19 |
| Selected programs | 71 |
| Selected families | 18 |
| January 1981 fixed-column inputs | 51 |
| NEC2DX free-field inputs | 71 |
| Required model and profile pairs | 122 |

Four programs have no applicable profile. In each case the required complex ground parameters at the two ends of the requested sweep are farther apart than the sum of the historical table tolerances. No single table can satisfy the entire sweep. Splitting into unrelated single-frequency runs would change the input contract. The remaining programs need no external ground tables. The private audit records the decisions for both profiles of all 75 programs.

This is an input count, with no measured pass rate. The [qualification protocol](qualification.md) counts one vote per selected program. With 71 selected models, 70 successes would give 98.59%. The sample falls short of the recommended 100 independent public models across multiple sources. Keep the original families together when adding sources and check for shared provenance beyond exact input matches.

## Reproduce the selection

Run from a checkout with the [authenticated model cache](../models/README.md), the [January 1981 build](../printed/README.md) and the [NEC2DX build](../fortran/README.md). The defaults look for `.build/model-sources`, `.build/printed/nec` and `.build/reference/nec2dx`. In a separate worktree, replace `.build` in the path options with the cache location. The following check reports only aggregate counts and a digest.

```sh
python -m compatibility.acceptance.reserve --sources .build/model-sources --build-root .build
```

The input plan SHA-256 is `0a5b8ef67acb049d1e1c909160707b82c40a8740b3c1b9678a45a33b3ccaee34`. It covers the selected models and their exact deck hashes, the audit and any ground requests. The candidate wheel and criteria are bound separately at freeze. Changing either cannot alter which input bytes were selected. Any change in the input plan stops staging.

Keep the inputs and audit private until the implementation and policy have frozen. Use a fresh directory below `.build` and the SHA-256 of the installed candidate wheel. The review team can then produce the final registration.

```sh
python -m compatibility.acceptance.reserve \
  --sources .build/model-sources --build-root .build \
  --candidate-sha256 "$WHEEL_SHA256" --output .build/reserve
python -m compatibility.acceptance.qualify .build/reserve/selection.json
```

Publish the final `selection_sha256` before the first capture. Retain the input plan digest separately. The [offline registrar](qualify.py) rejects reused development bytes, duplicate decks, malformed selections and a different criteria digest.

| Private path under the chosen output | Contents |
| --- | --- |
| `selection.json` | Registration for the scoring tool, including the actual reference executable hashes, candidate wheel digest, comparison criteria digest and required profiles. |
| `inputs/<id>/<profile>/input.nec` | Exact common input bytes for both sides of a comparison. No files are staged for excluded profiles. |
| `audit.json` | Original package and member identity, credit and reuse metadata, family, fingerprints, host directives, control labels, dimensions, trigger and output bounds, conversion records and every exclusion. |
| `ground.json` | List of eligible requests for a separate historical SOMNEC table. Each object has `id`, `profile` and decimal strings `eps`, `sigma` and `mhz`. This selection produces an empty list. |

The registrar refuses to overwrite the destination. Keep these files separate from the capture archive. Only the review team should invoke the verified historical executables during capture, once per eligible input, in isolated directories with time, output and memory limits. Preserve failures unchanged under the [frozen protocol](qualification.md). Host matrix scratch files stay outside the external results.

## Rules applied before capture

**Identity.** [Source verification](../models/acquire.py) checks the cached package against the [source manifest](../models/sources.tsv), including byte length and SHA-256. The pinned external inventory gives the deck, CSV and normalized record hashes. The audit preserves a stable identifier derived from the original input hash, the archive member path and the existing family label. Only numerical reconstructions are staged. Original package contents and private selections stay outside version control.

Three additional fingerprints compare the ordered numerical records, the geometry before GE, and the calculation apart from observation or frequency sampling. The last keeps the RP mode because it can change the propagation model. Reuse of a checked development calculation or its geometry, duplicate calculations, or identical geometries split between families require separate review. These checks combine with the prior source review. Numerical fingerprints alone cannot establish independent design provenance.

**Conversion.** [The serializer](reserve_cards.py) preserves card order, every numerical field and signed real zeros. Labels stay in the first two columns. A common CE replaces the original comments. The sole host substitution omits the audited [ZO measurement reference](../impedance/README.md). Its exact original fields and position are retained in the audit. A control after a trigger remains there even if the host application would evaluate requests in a different order.

Use explicit decimal points, right-aligned I3/I5 integer fields, and F10.5 geometry or E10.3 control fields for the fixed reader. When needed for an exact ten-column value, the signed exponent can follow the decimal mantissa directly. The free reader uses space-separated tokens of at most 20 characters. Only trailing positive zeros can be elided. An independent field readback must preserve every value exactly in at most 80 columns. The tool never rounds, truncates, resamples or drops observations to obtain a fit.

**Applicability and safety.** The [geometry checks](reserve_geometry.py) and [control checks](reserve_checks.py) use the historical [card and storage contracts](../contracts/requirements.tsv). They determine applicability independently of the candidate's feature coverage. This is a review of one authenticated archive. A successful check provides no safety guarantee for untrusted inputs.

- Check the target card vocabulary and explicit GE and EN. Block unreviewed file effects. Allow the historical fixed reader to use disk matrix blocks beyond 4,000 complex in-core entries.
- Expand tags, copies, reflections, rotations, mesh counts and potential patch subdivision before checking native storage. Check the 16-section symmetry matrix, closed connection walks, and the 30-entry expansion across both ends of each segment. Verify source, network and load addresses on the expanded structure.
- Check the control arrays, including the smaller driven network terminal storage on the printed build. Guard against a normalized impedance sweep beyond the 40 safe rows of FNORM. A sweep without that output has a different limit.
- Track when an observation actually requests a solution and whether a ground table is needed. For a positive conductivity `σ` and frequency `f` in MHz, the historical complex relative permittivity is `εr − j 59.96 × 299.8 × σ / f`. The relative table discrepancy must remain below `0.001`. Check the first-frequency table against the full monotone sweep and record disjoint endpoint acceptance regions when they make any common table impossible.

The unit tests use synthetic declarations by default. To additionally verify the authenticated archive and the pinned plan without creating a capture, run

```sh
NECNEO_RESERVE_SOURCES=.build/model-sources python -m unittest \
  tests.test_reserve tests.test_reserve_cards tests.test_reserve_checks
```
