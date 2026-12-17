# Tests and gaps by requirement

This crosswalk records the earlier research prototype. The [current card index](../../docs/cards.md) and [public evaluations](../../docs/qualification.md) cover the installable backend.

**Of 142 historical requirements, 53 have a link to at least one paired candidate and native listing.** Those pairs still differ in printed values. Another 70 have only native evidence in this index. The rest include narrower checks, refusals and open gaps. A requirement can describe many behaviors, so the counts measure what we can investigate. They give no percentage of backward compatibility.

The [crosswalk](crosswalk.tsv) extends the [requirements matrix](../contracts/requirements.tsv) with named examples, the observation each set supports and a specific open check. It includes **469 distinct keys** across both targets. These keys include generated cases, selected measurements, report mutations and unit tests. Several can refer to the same deck. The links were chosen by reading the cases and results. Merely finding a card in a deck would miss a discarded request or a failure on an earlier card.

| Requirements | Positive | Negative | Interaction | All three roles | Paired listing | Native only | No links |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1981 (142) | 142 | 73 | 129 | 71 | 53 | 70 | 0 |
| Later variants (34) | 31 | 21 | 28 | 16 | 5 | 21 | 0 |

The columns overlap. A positive case exercises ordinary use. A negative case probes an error, guard, refusal, known bad control or intentionally damaged report. An interaction tests a combination, ordering or contrast. Each key has a single role within a requirement. In **14** of the 73 historical rows with a negative case, all linked negative cases are corrupted reports. They test the comparator and leave the solver's response to adverse inputs open. A dash means no example was selected for that role.

## Look up a case or gap

Use Python 3.10+ from the project root. These commands read the saved evidence offline with the standard library.

```sh
python3 -B -S -m compatibility.coverage
python3 -B -S -m compatibility.coverage --show geometry.move_tags
python3 -B -S -m compatibility.coverage --case net/wave
python3 -B -S -m compatibility.coverage --target 1981 --missing links
python3 -B -S -m compatibility.coverage --target 1981 --missing negative
python3 -B -S -m compatibility.coverage --show network. --json
python3 -B -S -m unittest tests.test_coverage
```

`--show` matches an ID prefix. `--case` searches in reverse for a specific key. `--missing` accepts `positive`, `negative`, `interaction`, `paired` or `links`. `--target later` groups the port, free-reader, Sun-4 and xnec2c rows. JSON contains the selected contract rows, counts and a dictionary of evidence keyed by the exact identifiers in the TSV. Each entry gives a repository path and one-based file lines by variant. A unit-test variant is its full Python test name.

Three examples give a sense of what the evidence means.

- **`geometry.move_tags`** links the [same GM input](../changes/README.md) to both historical profiles and a missing-tag control. Both successful runs can print the expected tag while driving different segments.
- **`network.group`** links [a plane-wave run and controls](../lifetimes/README.md) to the distinction between declared lines and the solved network. The trigger that prints both definitions can still use only NT.
- **`geometry.nogroundcontact`** links [three settings of GE](../joins/README.md) with identical GN 1 and a wire starting on the plane. GE −1 and 0 retain the same open end. Their behavior differs when the geometry includes a z reflection.

Every historical entry and later variant now has at least one link. [Transforms after GF](../ngf/README.md) have direct-geometry controls. [Table limits](../limits/README.md) include both the 40-row normalized sweep and a plain 41-row control. The 41-row normalized case is a preflight rejection. Its [invalid read](../contracts/README.md#source-key-and-interpretation) remains a source finding.

## Evidence scopes

| Keys | What they establish |
| --- | --- |
| `study`, `public`, `edge`, `fixed`, `sun` | [Paired reports](../README.md) for NEC2DX study, canonical NEC2DX public, NEC2DX boundary, restored I3 and Sun-4 cases respectively. `paired` requires two completed reports with a matched structural trace. The printed difference counts cover the entire report, across all requirements. `declined` records a candidate refusal. `guard` records an excluded run. |
| `direct` | The [fixed-card candidate study](../printed_candidate/README.md) compares the PyTorch reports against the reconstructed 1981 program. `paired` requires matching layout. The 11 `projected` reports omit verified historical storage messages, so none enters the paired count. |
| `trace` | `intermediate` links [unrounded comparisons against 1981](../trace_1981/README.md). The three disk examples include a separate in-memory run as a capacity control. |
| `stage`, `cutoff` | `intermediate` links [instrumented NEC2DX and Torch values](../intermediates/README.md) on the original inputs. The wavelength and ground controls with altered inputs stay outside this comparison. |
| `angle`, `lex1981` | `parser` links [ground contacts and clipped angle lists](../joins/README.md#ground-boundary-controls) to candidate plans. `historical` links [lexical probes](../grammar/README.md#comment-labels-in-the-1981-listing) on the two fixed readers. |
| `seq`, `token` | [Ordered events and layouts](../sequences/README.md) or [reader probes](../grammar/README.md) with separate [candidate parser tests](../../tests/test_program.py). `events` and `parser` describe the scope of those checks. Two unsupported near-field sequences are `declined`. |
| `mutation`, `test` | `comparator` identifies a [deliberate listing change](../qualification.py) tested against each native and candidate layout. `unit` links a specific local test, including input policy and component checks. |
| `legacy`, `reader`, `guide`, `units` | `historical` links [reconstructed 1981 runs](../printed/README.md), reader examples, individual guide measurements and file records. A listing hash provides a rerun fingerprint. It cannot establish equality of one unextracted field. |
| `paper` | `historical` links [scored Part III table cells](../paper_tables/README.md) by section kind, grouped across examples for the reconstructed build. Seventeen uncertain readings remain excluded. |
| `wire`, `move`, `net` | `historical` links the reconstruction against fixed-reader NEC2DX for [wire comparisons](../historical/README.md), [GM tags](../changes/README.md) or [network lifetimes](../lifetimes/README.md). A capacity exclusion stays `guard`. |
| `surface`, `sweep`, `ngf`, `frozen` | `historical` identifies [public fixed-column pairs and fresh sweep controls](../surfaces/README.md), [saved-geometry comparisons](../ngf/README.md) or [load and network checks](../frozen/README.md). |
| `diag` | `historical` links [bounded diagnostic controls](../diagnostics/README.md) in the reconstruction and NEC2DX. Capacity checks end after declarations. |
| `join`, `patch_join` | `historical` links [wire contacts](../joins/README.md) and [patch subdivision](../patch_join/README.md) in the reconstruction and later readers. A geometry-only comparison can cover connectivity without solving. |
| `height` | `native` links an [upstream height deck](../ground_reference/README.md) compared in the author's Python implementations and NEC2DX. These are separate from the feasibility deck reconstructions. |
| `xnec`, `impedance` | `source` records [versioned command spellings](../impedance/README.md) from public archives. `historical` links the executable controls on the reconstruction and fixed-reader NEC2DX. |
| `limit` | `native` groups the reconstruction and three ports in [table-boundary checks](../limits/README.md). `guard` identifies a rejected input. |
| `probe`, `grid`, `plot`, `model` | `native` links [port probes, ground generators, plot files](../contracts/native.md) or [NEC2DX public runs](../models/README.md). Whole-file parser eligibility is recorded separately in the [input inventory](../contracts/README.md). |

`native_only` counts rows with at least one link and only `native` or `historical` scopes. For example, numerical agreement between two Fortran builds says nothing about a candidate that has yet to implement that operation. Seven historical rows have event checks without a paired listing comparison.

The [resolver](index.py) checks contract order, references, original probe membership, grouped variants, input hashes of generated probes, the canonical free-input join and the disposition of paired reports. It locates the named test methods without executing them. Use the [reproduction instructions](../reproduce.md) and the linked suites to rerun the measurements. Review the observations and open checks when evidence changes. A passing index check verifies the crosswalk's structure. Closing a requirement still calls for profile-specific acceptance criteria and independent review.
