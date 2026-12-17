# Tests and gaps by requirement

**Of 142 historical requirements, 53 have a link to at least one paired candidate and native listing.** Those pairs still differ in printed values. Another 71 have only native evidence in this index. The rest include narrower checks, refusals and open gaps. A requirement can describe many behaviors, so the counts measure what we can investigate. They give no percentage of backward compatibility.

The [crosswalk](crosswalk.tsv) extends the [requirements matrix](../contracts/requirements.tsv) with named examples, the observation each set supports and a specific open check. It includes **370 distinct keys** across both targets. These keys include generated cases, selected measurements, report mutations and unit tests. Several can refer to the same deck. The links were chosen by reading the cases and results. Merely finding a card in a deck would miss a discarded request or a failure on an earlier card.

| Requirements | Positive | Negative | Interaction | All three roles | Paired listing | Native only | No links |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1981 (142) | 136 | 68 | 128 | 63 | 53 | 71 | 0 |
| Later variants (34) | 28 | 19 | 25 | 13 | 5 | 20 | 2 |

The columns overlap. A positive case exercises ordinary use. A negative case probes an error, guard, refusal, known bad control or intentionally damaged report. An interaction tests a combination, ordering or contrast. Each key has a single role within a requirement. In **15** of the 68 historical rows with a negative case, all linked negative cases are corrupted reports. They test the comparator and leave the solver's response to adverse inputs open. A dash means no example was selected for that role.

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
- **`geometry.nogroundcontact`** has only an interaction. The `GE -1` input runs on an elevated wire. It cannot settle behavior for an endpoint on the ground.

Every historical entry now has at least one link. [Transforms after GF](../ngf/README.md) have direct-geometry controls. [Table limits](../limits/README.md) include both the 40-row normalized sweep and a plain 41-row control. The 41-row normalized case is a preflight rejection. Its [invalid read](../contracts/README.md#source-key-and-interpretation) remains a source finding.

## Evidence scopes

| Keys | What they establish |
| --- | --- |
| `study`, `public`, `edge`, `fixed`, `sun` | [Paired reports](../README.md) for NEC2DX study, canonical NEC2DX public, NEC2DX boundary, restored I3 and Sun-4 cases respectively. `paired` requires two completed reports with a matched structural trace. The printed difference counts cover the entire report, across all requirements. `declined` records a candidate refusal. `guard` records an excluded run. |
| `stage`, `cutoff` | `intermediate` links [instrumented NEC2DX and Torch values](../intermediates/README.md) on the original inputs. The wavelength and ground controls with altered inputs stay outside this comparison. |
| `seq`, `token` | [Ordered events and layouts](../sequences/README.md) or [reader probes](../grammar/README.md) with separate [candidate parser tests](../../tests/test_program.py). `events` and `parser` describe the scope of those checks. Two unsupported near-field sequences are `declined`. |
| `mutation`, `test` | `comparator` identifies a [deliberate listing change](../qualification.py) tested against each native and candidate layout. `unit` links a specific local test, including input policy and component checks. |
| `legacy`, `reader`, `guide`, `units` | `historical` links [reconstructed 1981 runs](../printed/README.md), reader examples, individual guide measurements and file records. A listing hash provides a rerun fingerprint. It cannot establish equality of one unextracted field. |
| `paper` | `historical` links [scored Part III table cells](../paper_tables/README.md) by section kind, grouped across examples for the reconstructed build. Seventeen uncertain readings remain excluded. |
| `wire`, `move`, `net` | `historical` links the reconstruction against fixed-reader NEC2DX for [wire comparisons](../historical/README.md), [GM tags](../changes/README.md) or [network lifetimes](../lifetimes/README.md). A capacity exclusion stays `guard`. |
| `surface`, `sweep`, `ngf` | `historical` identifies [public fixed-column pairs and fresh sweep controls](../surfaces/README.md) or [saved-geometry comparisons](../ngf/README.md). |
| `limit` | `native` groups the reconstruction and three ports in [table-boundary checks](../limits/README.md). `guard` identifies a rejected input. |
| `probe`, `grid`, `plot`, `model` | `native` links [port probes, ground generators, plot files](../contracts/native.md) or [NEC2DX public runs](../models/README.md). Whole-file parser eligibility is recorded separately in the [input inventory](../contracts/README.md). |

`native_only` counts rows with at least one link and only `native` or `historical` scopes. For example, numerical agreement between two Fortran builds says nothing about a candidate that has yet to implement that operation. Seven historical rows have event checks without a paired listing comparison.

The [resolver](index.py) checks contract order, references, original probe membership, grouped variants, input hashes of generated probes, the canonical free-input join and the disposition of paired reports. It locates the named test methods without executing them. Use the [reproduction instructions](../reproduce.md) and the linked suites to rerun the measurements. Review the observations and open checks when evidence changes. A passing index check verifies the crosswalk's structure. Closing a requirement still calls for profile-specific acceptance criteria and independent review.
