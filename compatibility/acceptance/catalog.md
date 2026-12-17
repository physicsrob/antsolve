# Supplementary blind catalog

The [catalog reader](catalog.py) locks an additional 34 complete public
programs from 34 design families. The [disclosed source index](evidence/phase3/qualification/catalog-index.json) records the member-by-member
choices across 194 published input files from two separately licensed
collections. Before registration, the index and the original files stayed outside the development checkout. Original files remain in external caches. The [primary reserve](reserve.md) stays separately
identifiable in the combined plan.

| Static screening | Primary | Supplement | Combined |
| --- | ---: | ---: | ---: |
| Programs entering profile checks | 75 | 34 | 109 |
| Programs with at least one eligible profile | 71 | 34 | 105 |
| Selected design families | 18 | 34 | 52 |
| January 1981 inputs | 51 | 30 | 81 |
| NEC2DX inputs | 71 | 34 | 105 |
| Eligible model and profile pairs | 122 | 64 | 186 |
| Historical ground table requests | 0 | 33 | 33 |

These are input counts. No historical or candidate simulation was used to
select the supplement. Under the [qualification rules](qualification.md),
104 joint passes out of 105 would meet the integer target of 99%. The family
count matters when interpreting results. Related models in the primary
reserve limit the number of independent design groups.

## Selection and provenance

The search covered publicly distributed example libraries and published
validation inputs. Leave collections with unresolved usage rights out of
qualification. A host-specific symbolic model that needs invented geometry
or a new execution trigger is also outside this selection.

The two retained inventories supply static numeric files under explicit
open-source terms. Each index member carries a commit, path, byte count
and Git blob identity. Each selected input and each accompanying notice
has an additional SHA-256. Preserve the publisher's notices and credit
when reproducing the private bundle. Public URLs, project identities,
licenses and design labels are in the disclosed index. Sources include [wireant](https://github.com/tanganyika/wireant/tree/633e2ebf0f3be9bc489b8fa9a63036ae70f0b5c2/examples) and [nec2-rs](https://github.com/CyberDev-space/nec2-rs/tree/00e30cd9ac96749238f4ee32bb4f8cf3102fc9eb/tests/fixtures/decks).

The index records the reason for each of the 160 preselection
omissions. These include alternate bands, scales or controls for one
design, shared provenance, repeated geometry, deliberate failure probes,
unreviewed external effects and conductors in or under finite ground.
Keep one representative per selected family. Retain the entire numeric
program in order. Only comments, delimiters, numeric spelling and default
padding change in the [common serializer](reserve_cards.py). The four
supplementary fixed-profile exclusions are documented in the [profile audit](evidence/phase3/qualification/audit.json). No observations, sweeps or control sequences were shortened.

The reader compares ordered records, geometry, calculations and exact deck
hashes. For small direct wire lists it also compares endpoint distances,
wire lengths and relative radii after normalization to six decimal places.
This catches some rotated, translated, rescaled or resegmented copies.
Transformed geometry and surface definitions still require provenance
review. No hash or geometric signature establishes authorship.

## Verify before registration

Use the original private object cache. These checks read only source data
and print aggregate totals and the input lock.

```sh
python -m compatibility.acceptance.catalog --sources .build/phase3-sources
python -m compatibility.acceptance.catalog --primary-sources .build/model-sources
```

| SHA-256 lock | Value |
| --- | --- |
| Source index | `b95164375a5f6069d5e51bfc5ccc74425de2ba50e6855e5044a313da92586487` |
| Supplementary plan | `6ff9c9fbf8eb8d6190993161fcd507e97597cdb899298c6ae5bc3909ae4f732e` |
| Combined plan | `dbea0ca55910ae83dfb5296d30a29d3917c36ca77ac23de21e46ff6246e53ea6` |

At freeze, the review team can bind the approved wheel, both authenticated
reference builds and the current comparison criteria in a fresh directory.
Registration uses the same file layout as the primary reserve.

```sh
python -m compatibility.acceptance.catalog \
  --primary-sources .build/model-sources --build-root .build \
  --candidate-sha256 "$WHEEL_SHA256" --output .build/combined-reserve
python -m compatibility.acceptance.qualify .build/combined-reserve/selection.json
```

Publish the registration digest before capture. Retain the original source
index alongside the audit. After disclosure, a reviewer can reproduce the
supplement from its index and the pinned public downloads.

```sh
python -m compatibility.acceptance.catalog \
  --fetch-index compatibility/acceptance/evidence/phase3/qualification/catalog-index.json --sources .build/recreated-catalog
```

The [offline tests](../../tests/test_catalog.py) use synthetic inputs and
in-memory downloads. They exercise source drift, missing identity, aggregate
locks, whole-program preservation and duplicate detection.
