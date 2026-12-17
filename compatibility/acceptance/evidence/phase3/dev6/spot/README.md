# dev6 spot check

**All five public designs passed in both NEC-2 profiles on the first attempt.** The [registration](freeze.md) at tag `compatibility-dev6` (commit `cc63828`) preceded every execution. The [decision](decision.json) covers all ten comparisons with the same wheel, numerical tolerances, reader and acceptance rules. No model was replaced or retried. Keep this small sample separate from the [two previous assessments](../../../../../../docs/qualification.md).

| Design | January 1981 | NEC2DX | Printed fields per profile | Changed at print precision, fixed / free |
| --- | --- | --- | ---: | ---: |
| Straight dipole | Pass | Pass | 8,958 | 0 / 0 |
| Curved dipole | Pass | Pass | 9,570 | 0 / 0 |
| Ground-plane vertical | Pass | Pass | 2,487 | 184 / 184 |
| Skywire loop | Pass | Pass | 4,041 | 4 / 5 |
| Eight-element Yagi | Pass | Pass | 65,848 | 0 / 0 |

All changes fell within the existing limits. The check supports these five voltage-driven wire programs. It cannot establish a general pass rate for unseen models.

## Verify

From any checkout containing the results, use `python -m unittest tests.test_qualification_evidence` to check the input identities, counts, build pins and decisions. The tag fixes the pre-run files. The following commit adds this report, [run metadata](run.json), [settings](settings.json), [reference index](references.json) and decision.

With the private archive in the original workspace, rescore the saved reports offline without launching any simulations. Use the tagged reader in a clean checkout if the reader has since changed.

```sh
spot=compatibility/acceptance/evidence/phase3/dev6/spot
digest=32272844f63475a58da10e5f40bc47ac7f985d395a8fdca8568773727e69e1c0
python -m compatibility.acceptance.qualify "$spot/selection.json" \
  --digest "$digest" --archive .build/dev6-freeze/run | cmp - "$spot/decision.json"
```

Use the [regression procedure](../../../../qualification.md#replay-a-candidate-against-retained-references) for another wheel. The original stage is `.build/dev6-freeze/stage`. Download locations and input hashes are in the [audit](audit.json). The source files, exact input bytes and full listings stay outside Git.
