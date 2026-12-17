# Independent second assessment

The [offline selector](fresh.py) registers 82 complete public programs from
27 contributing projects, grouped into 55 design families. This assessment
uses fresh designs after the [first selection](catalog.md). Development
examples and earlier assessment inputs are used only to check for reuse.
Selection used source files and static preflight. Neither solver was run.

| Inventory and screening | Count |
| --- | ---: |
| Public projects with a scoped inventory | 28 |
| Original program files in those inventories | 319 |
| Omitted files with a recorded reason | 237 |
| Retained programs | 82 |
| Projects contributing at least one program | 27 |
| Design families | 55 |
| Required January 1981 inputs | 60 |
| Required NEC2DX inputs | 82 |
| Eligible program and profile pairs | 142 |

Each program receives one vote across its required profiles. Under the
[existing qualification rules](qualification.md), all 82 must pass to meet
99%. One failure gives 81/82, or 98.78%. The search fell short of the
100-model goal. Report the outcome separately from the first assessment
and publish the family and source breakdowns after registration. Related
designs limit the independence of even a perfect score.

## Selection

The search covered licensed public validation suites, educational
examples, numerical collections and published engineering designs.
The private index lists the exact scope for each inventoried project.
The counts above cover those scopes. Several other collections were
unsuitable because redistribution terms, third-party rights or provenance
were unclear. The selection excludes personal experiments, generated
variants, deliberate failure probes and host-specific programs requiring
an invented control, expression evaluation or conversion of another
simulator's format.

A design can share an antenna class with an earlier example. Check its
dimensions, materials, construction, electrical connections and cited
origin. Exclude direct derivatives, translations, alternate frequencies,
different segmentations, alternate output requests and scaled copies.
Keep related but materially different designs in one family, including
cases where independent publications describe related hardware.
Every retained file has a design rationale. A separate reviewer checked
the source inventory, rights evidence, overlap, decoded fields and bounds.

The selector authenticates both earlier input plans and compares hashes
for original bytes, ordered records, geometry, physical calculations and
serialized inputs. It includes each earlier job in a multi-job program.
Git blob comparisons also cover omitted members of the first supplemental
index. For direct lists of up to 100 wires, it compares normalized wire
lengths, relative radii and endpoint distances at six decimal places.
A second comparison expands supported straight-wire transformations and
compares relative lengths and endpoint distances at five decimal places
for two to 200 wires. These signatures can collide, especially on a lone
wire. A collision is grounds for exclusion here and does not imply common
authorship. Other geometry and differing numerical representations still
require manual review.

Keep the entire numeric program in the published order. Replace blank
lines and CM/CE records anywhere with a common title. The
[shared serializer](reserve_cards.py) changes delimiters, default padding
and numeric spelling while preserving the decimal fields. Do not trim
sweeps or add execution requests. All programs must fit at least one
historical profile. The [shared checks](reserve_checks.py) and
[geometry review](reserve_geometry.py) record any inapplicable profiles
before capture. The selector conservatively excludes field or execution
requests preceding the first voltage excitation. Each eligible program
is limited to 1,536 equations, 256 frequency visits, 250,000 observation
points and 2²³ for the product of frequency visits and squared equation
count. These checks apply only to the reviewed files.

## Verify offline

Keep the object cache outside the repository. The [disclosed index](evidence/phase3/fresh/source-index.json)
identifies the project, source commit, license, attribution, notice
files and inventory pattern. Each inventoried member has a path, byte
length, Git blob ID and decision. For every retained model and notice, the
selector verifies length, SHA-256 and the blob ID. The 82 originals and 77
notice entries refer to 155 distinct objects.

| SHA-256 lock | Value |
| --- | --- |
| Private index | `b5f9f1004fd3d3e6411128ef02d03301e9891a596327bc8aef9e62516b693ec9` |
| Second input plan | `d64633e5ce9b305fa0192aa822c71040afe07adeebe80bfc43bd0cca04164844` |

From a checkout with the three source caches under `.build`, run the
following before registration. The command reconstructs the input plan
and prints only aggregate counts and its digest. No network or candidate
installation is required.

```sh
python -m compatibility.acceptance.fresh \
  --sources .build/phase3-fresh \
  --primary-sources .build/model-sources \
  --catalog-sources .build/phase3-sources
```

The plan covers all profile decisions, ordered input hashes, source
metadata, grounds and the index digest. It is independent of the wheel.
The [offline tests](../../tests/test_fresh.py) use synthetic programs and
mock downloads to check provenance, duplicate detection, card order,
resource bounds and lock failures.

## Register at freeze

The [registration](evidence/phase3/fresh/freeze.md) pins the reviewed scorer, both reference builds, criteria and candidate.
Use a capture revision that accepts this input lock. The registration step
binds those inputs to the build and criteria digests in a new private
directory. Publish the resulting selection digest before the first capture.

```sh
python -m compatibility.acceptance.fresh \
  --candidate-sha256 "$WHEEL_SHA256" --output .build/second-reserve
python -m compatibility.acceptance.qualify .build/second-reserve/selection.json
```

The [input audit](evidence/phase3/fresh/audit.json) records the source program and profile decisions. Preserve all notices and
credits when reproducing source material. A reviewer with the disclosed
index can retrieve the pinned public objects into an empty cache and
recheck the same locks. The two earlier source caches are still required.

```sh
DISCLOSED_INDEX=compatibility/acceptance/evidence/phase3/fresh/source-index.json
python -m compatibility.acceptance.fresh \
  --fetch-index "$DISCLOSED_INDEX" --sources .build/recreated-second
```
